import urllib.parse
from pathlib import Path
from typing import List, Optional
from pydantic import Field, field_validator
from snippy_ng.metadata import ReferenceMetadata
from snippy_ng.pipelines import PipelineBuilder, SnippyPipeline
from snippy_ng.stages.reporting import PrintVcfHistogram, SampleReport
from snippy_ng.stages.stats import (
    FastaCompositionStats,
    SampleQcSummary,
    SamtoolsAlignmentQcStats,
    SeqKitReadStatsBasic,
    VcfStats,
)
from snippy_ng.stages.mapping import Minimap2LongReadAligner
from snippy_ng.stages.filtering import BamReferenceValidator, SamtoolsFilter
from snippy_ng.stages.vcf import (
    AddDeletionsToVCF,
    CollapseDiploidGenotypes,
    VariantContextFilter,
    VariantQualityFilter,
    VcfConsensusFilter,
    VcfNormalisationLong,
    VcfPassFilter,
    VcfToTab,
)
from snippy_ng.stages.compression import CramCompressor, VcfCompressor
from snippy_ng.stages.clean_reads import SeqkitCleanLongReads
from snippy_ng.stages.calling import (
    FreebayesCallerLong,
    Clair3Caller,
    LongbowClair3ModelSelector,
    PostDownloadClair3ModelSelector,
)
from snippy_ng.stages.consequences import BcftoolsConsequencesCaller
from snippy_ng.stages.consensus import BcftoolsPseudoAlignment
from snippy_ng.stages.masks import (
    DepthBedsFromBam,
    ApplyDepthMaskToFasta,
    ApplyMask,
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
from snippy_ng.utils.gather import strip_bio_suffixes
from snippy_ng.utils.clair3_models import choose_model, ensure_models_available
from snippy_ng.logging import logger


class LongPipelineBuilder(PipelineBuilder):
    """Builder for long-read SNP calling pipeline."""

    reference: Optional[Path] = Field(
        default=None, description="Reference genome file path"
    )
    reference_accession: Optional[str] = Field(
        default=None, description="Reference assembly accession to download"
    )
    reads: Optional[List[Path]] = Field(
        default=None, description="Long read FASTQ files (one or more)"
    )

    @field_validator("reads", mode="before")
    @classmethod
    def _coerce_reads(cls, value):
        if value is None:
            return None
        if isinstance(value, (str, Path)):
            return [value]
        return value

    reads_accession: Optional[str] = Field(
        default=None, description="SRA read accession to download"
    )
    reads_url: Optional[str] = Field(
        default=None, description="HTTP(S) URL of a long-read FASTQ file"
    )
    bam: Optional[Path] = Field(default=None, description="Pre-aligned BAM/CRAM file")
    vcf: Optional[Path] = Field(
        default=None, description="Use an existing VCF instead of calling variants"
    )
    prefix: str = Field(default="snippy", description="Output file prefix")
    clean_reads: bool = Field(
        default=False, description="Clean reads with SeqKit before alignment"
    )
    min_read_len: int = Field(default=1000, description="Minimum read length")
    min_read_qual: float = Field(default=10, description="Minimum read quality")
    downsample: Optional[float] = Field(
        default=None, description="Target coverage for downsampling"
    )
    aligner: str = Field(default="minimap2", description="Aligner to use")
    aligner_opts: str = Field(default="", description="Additional aligner options")
    minimap_preset: str = Field(default="map-ont", description="Minimap2 preset")
    caller: str = Field(
        default="clair3", description="Variant caller (clair3 or freebayes)"
    )
    caller_opts: str = Field(default="", description="Additional caller options")
    model: Optional[Path] = Field(default=None, description="Clair3 model path")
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
        default=10, description="Minimum mapping quality for calls and depth masks"
    )
    max_clip_fraction: Optional[float] = Field(
        default=None,
        ge=0,
        le=1,
        description="Optional maximum terminal clipping fraction for long-read alignments",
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
        """Build and return the long-read pipeline."""
        stages = []
        globals = {"prefix": self.prefix}
        stats_tsv = None
        sample_name = self.sample_name
        if sample_name is None and self.bam:
            sample_name = strip_bio_suffixes(Path(self.bam).name)
        if sample_name is None and self.reads:
            sample_name = strip_bio_suffixes(Path(self.reads[0]).name)
        if sample_name is None and self.reads_url:
            sample_name = strip_bio_suffixes(
                Path(urllib.parse.urlparse(self.reads_url).path).name
            )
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

        if self.reads_url and self.reads_accession:
            raise ValueError("Provide either reads_url or reads_accession, not both.")

        # Download reads from a URL or SRA accession if provided
        if self.reads_url:
            current_reads = download_url_reads(self.reads_url, stages)
        elif self.reads_accession:
            current_reads = download_reads(
                self.reads_accession,
                stages,
                combine_pairs=True,
            )
        else:
            current_reads = list(self.reads) if self.reads else []

        # Track current reads through potential cleaning and downsampling

        if not current_reads and not self.bam:
            raise ValueError("At least one of reads or bam must be provided.")
        if self.vcf and not self.bam:
            raise ValueError(
                "A BAM/CRAM file must be provided when using an existing VCF; the alignment is required for depth masks and QC."
            )

        # Clean reads
        if self.clean_reads and current_reads:
            clean_reads_stage = SeqkitCleanLongReads(
                reads=current_reads,
                min_length=self.min_read_len,
                min_qscore=self.min_read_qual,
                **globals,
            )
            # Update reads to use cleaned reads
            current_reads = [clean_reads_stage.output.cleaned_reads]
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
            # Update reads to use downsampled reads (convert to strings for Pydantic)
            current_reads = [downsample_stage.output.downsampled_r1]
            if downsample_stage.output.downsampled_r2:
                current_reads.append(downsample_stage.output.downsampled_r2)
            stages.append(downsample_stage)

        # Clair3 model selection (only needed when calling with clair3 and no pre-called VCF)
        clair3_model = self.model
        if clair3_model is None and self.caller == "clair3" and self.vcf is None:
            # Prefer the basecall model id in the read header: it is available
            # before the pipeline runs and avoids the Longbow prediction step.
            header_reads = next(
                (Path(reads) for reads in self.reads or [] if Path(reads).exists()),
                None,
            )
            if header_reads is not None:
                clair3_model = choose_model(header_reads)
                if clair3_model is not None:
                    logger.info(
                        f"Selected Clair3 model '{clair3_model}' from the read header basecall model id."
                    )

            if clair3_model is None:
                if not current_reads:
                    raise ValueError(
                        "Clair3 model can not be auto-detected without reads. Provide --model when using BAM/CRAM input."
                    )
                ensure_models_available()
                selector_cls = (
                    LongbowClair3ModelSelector
                    if header_reads is not None
                    else PostDownloadClair3ModelSelector
                )
                model_selector = selector_cls(reads=Path(current_reads[0]), **globals)
                stages.append(model_selector)
                clair3_model = model_selector.output.clair3_model

        # Aligner
        if self.bam:
            aligned_reads = self.bam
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
            stats_tsv = getattr(stats_stage.output, "stats_tsv", None)
            # Minimap2
            if self.aligner == "minimap2":
                aligner_stage = Minimap2LongReadAligner(
                    reads=current_reads,
                    reference=reference_file,
                    reference_index=reference_index,
                    aligner_opts=self.aligner_opts,
                    minimap_preset=self.minimap_preset,
                    max_clip_fraction=self.max_clip_fraction,
                    **globals,
                )
            else:
                raise ValueError(f"Unsupported aligner '{self.aligner}'")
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
            if self.caller == "clair3":
                platform = "ont"
                if "hifi" in str(clair3_model).lower():
                    platform = "hifi"
                caller_stage = Clair3Caller(
                    bam=aligned_reads,
                    reference=reference_file,
                    reference_index=reference_index,
                    clair3_model=clair3_model,
                    min_mapping_quality=self.min_mapping_quality,
                    sample_name=sample_name,
                    additional_options=self.caller_opts,
                    platform=platform,
                    **globals,
                )
            else:
                caller_stage = FreebayesCallerLong(
                    bam=aligned_reads,
                    bam_index=align_filter.output.bai,
                    reference=reference_file,
                    reference_index=reference_index,
                    min_mapping_quality=self.min_mapping_quality,
                    sample_name=sample_name,
                    additional_options=self.caller_opts,
                    **globals,
                )
            stages.append(caller_stage)
            variants_file = caller_stage.output.vcf

        vcf_normalisation = VcfNormalisationLong(
            vcf=variants_file,
            reference=reference_file,
            reference_index=reference_index,
            **globals,
        )
        stages.append(vcf_normalisation)
        variants_file = vcf_normalisation.output.vcf

        if self.vcf_quality_filter:
            quality_filter_options = {
                "caller": self.caller,
                "platform": "ont",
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
            output_path=Path(f"{self.prefix}.all.vcf"),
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
            pipeline_type="long",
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
                title=f"{sample_name or self.prefix} Sample Report",
                sample_name=sample_name,
                variant_scope=self.report_scope,
                window_size=self.report_window_size,
                exclude_supplementary=self.caller == "clair3",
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
