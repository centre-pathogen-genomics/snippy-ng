import urllib.parse
from pathlib import Path
from typing import Optional, List
from pydantic import Field, field_validator
from snippy_ng.metadata import ReferenceMetadata
from snippy_ng.pipelines import PipelineBuilder, SnippyPipeline
from snippy_ng.stages.clean_reads import FastpCleanReads
from snippy_ng.stages.reporting import PrintVcfHistogram, SampleReport
from snippy_ng.stages.stats import (
    FastaCompositionStats,
    SampleQcSummary,
    SamtoolsAlignmentQcStats,
    SeqKitReadStatsBasic,
    VcfStats,
)
from snippy_ng.stages.mapping import (
    BWAMEMShortReadAligner,
    Minimap2ShortReadAligner,
    MinibwaShortReadAligner,
)
from snippy_ng.stages.filtering import BamReferenceValidator, SamtoolsFilter
from snippy_ng.stages.vcf import (
    AddDeletionsToVCF,
    CollapseDiploidGenotypes,
    VariantContextFilter,
    VariantQualityFilter,
    VcfConsensusFilter,
    VcfNormalisationShort,
    VcfPassFilter,
    VcfToTab,
)
from snippy_ng.stages.calling import FreebayesCaller
from snippy_ng.stages.consequences import BcftoolsConsequencesCaller
from snippy_ng.stages.consensus import BcftoolsPseudoAlignment
from snippy_ng.stages.compression import CramCompressor, VcfCompressor
from snippy_ng.stages.masks import (
    ApplyMask,
    DepthBedsFromBam,
    ApplyDepthMaskToFasta,
    MaskMixedSites,
    MinDepthThresholdFromBam,
)
from snippy_ng.stages.copy import CopyFile, FinaliseFasta
from snippy_ng.pipelines.common import (
    download_reference,
    download_reads,
    download_url_reads,
    load_or_prepare_reference,
    get_download_stage_outputs,
)
from snippy_ng.utils.gather import strip_bio_suffixes, strip_read_direction_suffix


class ShortPipelineBuilder(PipelineBuilder):
    """Builder for short-read SNP calling pipeline."""

    reference: Optional[Path] = Field(
        default=None, description="Reference genome file path"
    )
    reference_accession: Optional[str] = Field(
        default=None, description="Reference assembly accession to download"
    )
    reads: List[str | Path] = Field(
        default_factory=list,
        description="Short read files (FASTQ, R1 and optionally R2) or HTTP(S) URLs",
    )

    @field_validator("reads", mode="before")
    @classmethod
    def _normalize_reads(cls, value):
        if value is None:
            return []
        normalized = []
        for read in value:
            if isinstance(read, str) and read.lower().startswith(("http://", "https://")):
                normalized.append(read)
            else:
                normalized.append(Path(read))
        return normalized
    reads_accession: Optional[str] = Field(
        default=None, description="SRA read accession to download"
    )
    prefix: str = Field(default="snippy", description="Output file prefix")
    bam: Optional[Path] = Field(default=None, description="Pre-aligned BAM/CRAM file")
    vcf: Optional[Path] = Field(
        default=None, description="Use an existing VCF instead of calling variants"
    )
    downsample: Optional[float] = Field(
        default=None, description="Target coverage for downsampling"
    )
    clean_reads: bool = Field(default=False, description="Clean reads with fastp")
    min_read_len: int = Field(default=15, description="Minimum read length")
    min_read_qual: float = Field(default=20, description="Minimum read quality")
    aligner: str = Field(
        default="minimap2", description="Aligner to use (minimap2 or bwamem)"
    )
    aligner_opts: str = Field(default="", description="Additional aligner options")
    caller_opts: str = Field(default="", description="Additional caller options")
    mask: Optional[Path] = Field(
        default=None, description="BED file with regions to mask"
    )
    min_depth: Optional[int] = Field(
        default=None,
        description="Mask regions in the output fasta with Ns if the read depth is below this threshold. If not set, the threshold is derived from the BAM depth (median - 2*MAD)",
    )
    min_qual: Optional[float] = Field(
        default=None,
        description="Override the SNP and indel QUAL thresholds in the variant quality filter",
    )
    min_mapping_quality: int = Field(
        default=30,
        description="Minimum mapping quality for FreeBayes calls and depth masks",
    )
    sample_name: Optional[str] = Field(
        default=None, description="Optional sample name override for output tables"
    )
    add_deletions_to_vcf: bool = Field(
        default=True,
        description="Add zero-depth regions to VCF as symbolic deletion blocks",
    )
    haploid: bool = Field(
        default=True,
        description="Collapse diploid genotypes to haploid genotypes after consequence calling",
    )
    vcf_quality_filter: bool = Field(
        default=True, description="Apply the variant quality filter to the output VCF"
    )
    vcf_context_filter: bool = Field(
        default=True, description="Apply local-context variant filters to the output VCF"
    )
    report: bool = Field(default=True, description="Create per-sample HTML report")
    report_scope: str = Field(
        default="pass", description="Variant scope for the sample report: pass or all"
    )
    report_window_size: int = Field(
        default=100, description="Base pairs of context around each report variant"
    )

    def build(self) -> SnippyPipeline:
        """Build and return the short-read pipeline."""
        stages = []
        globals = {"prefix": self.prefix}
        stats_tsv = None
        sample_name = self.sample_name
        if sample_name is None and self.bam:
            sample_name = strip_bio_suffixes(Path(self.bam).name)
        if sample_name is None and self.reads:
            first_read = self.reads[0]
            read_name = (
                Path(urllib.parse.urlparse(first_read).path).name
                if isinstance(first_read, str)
                else Path(first_read).name
            )
            sample_name = strip_read_direction_suffix(
                strip_bio_suffixes(read_name)
            )
        reference_input = self.reference
        reference_input = self.reference

        if self.reference_accession:
            reference_input = download_reference(
                self.reference_accession,
                stages,
                output_directory=Path("reference"),
            )
        if reference_input is None:
            raise ValueError(
                "Reference genome path or reference accession must be provided."
            )

        # Setup reference (load existing or prepare new)
        setup = load_or_prepare_reference(
            reference_path=reference_input,
            output_directory=Path("reference"),
        )
        reference_file = setup.output.reference
        features_file = setup.output.gff
        reference_index = setup.output.reference_index
        ref_metadata = ReferenceMetadata(setup.output.metadata)
        stages.append(setup)

        if self.reads_accession and self.reads:
            raise ValueError("Provide either reads or a reads accession, not both.")

        # Download URL reads and SRA accession reads
        current_reads: list[Path] = []
        for read in self.reads:
            if isinstance(read, str):
                current_reads.extend(download_url_reads(read, stages))
            else:
                current_reads.append(Path(read))
        if self.reads_accession:
            current_reads.extend(
                download_reads(
                    self.reads_accession,
                    stages,
                )
            )

        if not current_reads and not self.bam:
            raise ValueError("At least one of reads or bam must be provided.")
        if self.vcf and not self.bam:
            raise ValueError(
                "A BAM/CRAM file must be provided when using an existing VCF; the alignment is required for depth masks and QC."
            )

        # Clean reads (optional)
        if self.clean_reads and current_reads:
            clean_reads_stage = FastpCleanReads(
                reads=current_reads,
                min_length=self.min_read_len,
                min_quality=self.min_read_qual,
                **globals,
            )
            # Update reads to use cleaned reads
            current_reads = [clean_reads_stage.output.cleaned_r1]
            if clean_reads_stage.output.cleaned_r2:
                current_reads.append(clean_reads_stage.output.cleaned_r2)
            stages.append(clean_reads_stage)

        if self.downsample and current_reads:
            from snippy_ng.stages.downsample import RasusaDownsampleReadsByCoverage

            # We need the genome length at run time (once we know the reference)
            downsample_stage = RasusaDownsampleReadsByCoverage(
                ref_metadata=ref_metadata,
                coverage=self.downsample,
                reads=current_reads,
                **globals,
            )
            # Update reads to use downsampled reads
            current_reads = [downsample_stage.output.downsampled_r1]
            if downsample_stage.output.downsampled_r2:
                current_reads.append(downsample_stage.output.downsampled_r2)
            stages.append(downsample_stage)

        if self.bam:
            if sample_name is None:
                sample_name = strip_bio_suffixes(Path(self.bam).name)
            aligned_reads = Path(self.bam).absolute()
            stages.append(
                BamReferenceValidator(
                    bam=aligned_reads,
                    reference=reference_file,
                    reference_index=reference_index,
                    **globals,
                )
            )
        else:
            # SeqKit read statistics
            stats_stage = SeqKitReadStatsBasic(
                reads=current_reads, sample_name=sample_name, **globals
            )
            stages.append(stats_stage)
            stats_tsv = stats_stage.output.stats_tsv
            # Aligner
            if self.aligner == "bwamem":
                aligner_stage = BWAMEMShortReadAligner(
                    reads=current_reads,
                    reference=reference_file,
                    reference_index=reference_index,
                    aligner_opts=self.aligner_opts,
                    **globals,
                )
            elif self.aligner == "minibwa":
                aligner_stage = MinibwaShortReadAligner(
                    reads=current_reads,
                    reference=reference_file,
                    aligner_opts=self.aligner_opts,
                    **globals,
                )
            else:
                # Minimap2
                aligner_stage = Minimap2ShortReadAligner(
                    reads=current_reads,
                    reference=reference_file,
                    aligner_opts=self.aligner_opts,
                    **globals,
                )

            if current_reads and sample_name is None:
                sample_name = strip_bio_suffixes(Path(current_reads[0]).name)
            aligned_reads = aligner_stage.output.bam
            stages.append(aligner_stage)

        # Filter alignment
        align_filter = SamtoolsFilter(
            bam=aligned_reads, reference=reference_file, **globals
        )
        aligned_reads = align_filter.output.bam
        stages.append(align_filter)

        alignment_qc = SamtoolsAlignmentQcStats(
            bam=aligned_reads,
            reference=reference_file,
            sample_name=sample_name,
            **globals,
        )
        stages.append(alignment_qc)

        # Derive the minimum depth threshold from the BAM depth unless a fixed value was given
        min_depth_file = None
        if self.min_depth is None:
            depth_threshold = MinDepthThresholdFromBam(
                bam=aligned_reads, min_depth=0, **globals
            )
            stages.append(depth_threshold)
            min_depth_file = depth_threshold.output.threshold_txt
        fixed_min_depth = self.min_depth if self.min_depth is not None else 0

        # Filter VCF
        variants_file = self.vcf
        if variants_file is None:
            caller = FreebayesCaller(
                bam=aligned_reads,
                bam_index=align_filter.output.bai,
                reference=reference_file,
                reference_index=reference_index,
                additional_options=self.caller_opts,
                min_mapping_quality=self.min_mapping_quality,
                sample_name=sample_name,
                **globals,
            )
            stages.append(caller)
            variants_file = caller.output.vcf

        vcf_normalisation = VcfNormalisationShort(
            vcf=variants_file,
            reference=reference_file,
            **globals,
        )
        stages.append(vcf_normalisation)
        variants_file = vcf_normalisation.output.vcf

        if self.vcf_quality_filter:
            quality_filter_options = {
                "caller": "freebayes",
                "platform": "illumina",
                "min_depth": fixed_min_depth,
                "min_depth_file": min_depth_file,
            }
            if self.min_qual is not None:
                quality_filter_options["min_qual_snp"] = self.min_qual
                quality_filter_options["min_qual_indel"] = self.min_qual
            quality_filter = VariantQualityFilter(
                vcf=variants_file, **quality_filter_options, **globals
            )
            if quality_filter.enabled:
                stages.append(quality_filter)
                variants_file = quality_filter.output.vcf

        depth_beds = DepthBedsFromBam(
            bam=aligned_reads,
            min_depth=fixed_min_depth,
            min_depth_file=min_depth_file,
            **globals,
        )
        stages.append(depth_beds)

        if self.add_deletions_to_vcf:
            # Add zero-depth regions to VCF as symbolic deletion blocks
            add_deletions = AddDeletionsToVCF(
                zero_depth_bed=depth_beds.output.zero_depth_bed,
                low_depth_bed=depth_beds.output.min_depth_bed,
                vcf=variants_file,
                reference=reference_file,
                **globals,
            )
            stages.append(add_deletions)
            variants_file = add_deletions.output.vcf

        if self.vcf_context_filter:
            context_filter = VariantContextFilter(
                vcf=variants_file,
                **globals,
            )
            if context_filter.enabled:
                stages.append(context_filter)
                variants_file = context_filter.output.vcf

        # Consequences calling
        consequences = BcftoolsConsequencesCaller(
            variants=variants_file,
            features=features_file,
            reference=reference_file,
            **globals,
        )
        stages.append(consequences)

        variants_file = consequences.output.annotated_vcf
        if self.haploid:
            collapse_genotypes = CollapseDiploidGenotypes(
                vcf=variants_file,
                **globals,
            )
            stages.append(collapse_genotypes)
            variants_file = collapse_genotypes.output.vcf

        final_vcf = CopyFile(
            input=variants_file,
            output_path=f"{self.prefix}.all.vcf",
        )
        stages.append(final_vcf)
        variants_file = final_vcf.output.copied_file

        vcf_stats = VcfStats(vcf=variants_file, sample_name=sample_name, **globals)
        stages.append(vcf_stats)

        # Compress VCF
        gzip_vcf = VcfCompressor(input=variants_file, **globals)
        stages.append(gzip_vcf)

        # Filter to PASS-only variants
        pass_filter = VcfPassFilter(vcf=variants_file, **globals)
        stages.append(pass_filter)

        variants_tab = VcfToTab(vcf=pass_filter.output.vcf, **globals)
        stages.append(variants_tab)

        # The consensus applies PASS variants plus the synthetic ZERODEPTH blocks,
        # which are kept out of snippy.pass.vcf.
        consensus_filter = VcfConsensusFilter(vcf=variants_file, **globals)
        stages.append(consensus_filter)

        # Pseudo-alignment
        pseudo = BcftoolsPseudoAlignment(
            ref_metadata=ref_metadata,
            vcf=consensus_filter.output.vcf,
            reference=reference_file,
            **globals,
        )
        stages.append(pseudo)

        # Track the current reference/fasta through the masking stages
        current_fasta = pseudo.output.fasta

        # Mask sites flagged with the MIXEDSITE VCF filter using the full-call VCF
        mixed_sites = MaskMixedSites(
            fasta=current_fasta,
            vcf=variants_file,
            **globals,
        )
        stages.append(mixed_sites)
        current_fasta = mixed_sites.output.masked_fasta

        # Apply minimum-depth masking after consensus so the reference bases still
        # match VCF REF alleles while bcftools consensus is running.
        if self.min_depth != 0:
            depth_mask = ApplyDepthMaskToFasta(
                fasta=current_fasta,
                mask_bed=depth_beds.output.min_depth_bed,
                min_depth=fixed_min_depth,
                min_depth_file=min_depth_file,
                **globals,
            )
            stages.append(depth_mask)
            current_fasta = depth_mask.output.masked_fasta

        # Apply user mask if provided
        if self.mask:
            user_mask = ApplyMask(fasta=current_fasta, mask_bed=self.mask, **globals)
            stages.append(user_mask)
            current_fasta = user_mask.output.masked_fasta

        # Copy final masked consensus to standard output location
        copy_final = FinaliseFasta(
            input=current_fasta, output_path=f"{self.prefix}.fna", **globals
        )
        stages.append(copy_final)

        fasta_qc = FastaCompositionStats(
            fasta=copy_final.output.fasta,
            sample_name=sample_name,
            **globals,
        )
        stages.append(fasta_qc)

        sample_qc = SampleQcSummary(
            sample_name=sample_name or self.prefix,
            pipeline_type="short",
            reads_tsv=stats_tsv,
            alignment_tsv=alignment_qc.output.summary_tsv,
            vcf_summary_tsv=vcf_stats.output.summary_tsv,
            fasta_tsv=fasta_qc.output.summary_tsv,
            **globals,
        )
        stages.append(sample_qc)

        # Compress BAM to CRAM with embedded reference
        cram_compressor = CramCompressor(
            input=aligned_reads,
            reference=reference_file,
        )
        stages.append(cram_compressor)

        sample_report_stage = None
        if self.report:
            report_vcf = (
                pass_filter.output.vcf
                if self.report_scope == "pass"
                else variants_file
            )
            sample_report_stage = SampleReport(
                vcf=report_vcf,
                alignment=aligned_reads,
                reference=reference_file,
                reference_index=reference_index,
                title=f"{sample_name.title()} Sample Report"
                if sample_name
                else f"{self.prefix.title()} Sample Report",
                sample_name=sample_name,
                variant_scope=self.report_scope,
                window_size=self.report_window_size,
                **globals,
            )
            stages.append(sample_report_stage)

        # Print VCF histogram to terminal
        vcf_histogram = PrintVcfHistogram(vcf_path=variants_file, **globals)
        stages.append(vcf_histogram)

        keep_files = [
            copy_final.output.fasta,
            gzip_vcf.output.gz,
            pass_filter.output.vcf,
            variants_tab.output.tab,
            cram_compressor.output.cram,
            vcf_stats.output.summary_tsv,
            vcf_stats.output.breakdown_tsv,
            sample_qc.output.qc_tsv,
        ]
        if self.min_depth is None:
            keep_files.append(depth_threshold.output.threshold_txt)
        keep_files.extend(setup.output.paths)
        keep_files.extend(get_download_stage_outputs(stages))
        if sample_report_stage is not None:
            keep_files.append(sample_report_stage.output.rendered)
        return SnippyPipeline(stages=stages, outputs_to_keep=keep_files)
