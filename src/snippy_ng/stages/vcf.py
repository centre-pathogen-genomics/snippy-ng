import os
from pathlib import Path
from typing import Annotated, List, Literal, Optional

from snippy_ng.stages import BaseStage, BaseOutput
from snippy_ng.dependencies import bcftools
from snippy_ng.envvars import EnvVarFloat, EnvVarInt, candidate_envvar_names
from snippy_ng.logging import logger
from snippy_ng.stages.masks import resolve_min_depth
from snippy_ng.utils.vcf import filter_variant_context_vcf
from pydantic import Field

HET_GT = {"0/1", "1/0", "0|1", "1|0"}
HOM_REF_GT = {"0/0", "0|0"}
HOM_ALT_GT = {"1/1", "1|1"}
MIXED_SITE_GT_FILTER = " || ".join(f'GT="{gt}"' for gt in HET_GT)

# Caller/platform defaults from the simplified rules in Ryan Wick's ONT
# variant-calling study. Environment variables override these when set.
VARIANT_QUALITY_DEFAULTS: dict[tuple[str, str], dict[str, float]] = {
    ("illumina", "freebayes"): {
        "min_qual_snp": 60.0,
        "min_qual_indel": 60.0,
        "min_qual_over_depth": 15.0,
        "min_af": 0.6,
        "min_mqm": 50.0,
    },
    ("ont", "freebayes"): {
        "min_qual_snp": 40.0,
        "min_qual_indel": 100.0,
        "min_qual_over_depth": 8.0,
        "min_af": 0.6,
        "min_mqm": 0.0,
    },
    ("ont", "clair3"): {
        "min_qual_snp": 15.0,
        "min_qual_indel": 15.0,
        "min_qual_over_depth": 0.0,
        "min_af": 0.5,
        "min_mqm": 0.0,
    },
}

VARIANT_QUALITY_ENV_VARS = {
    "min_qual_snp": "VARIANT_QUALITY_MIN_QUAL_SNP",
    "min_qual_indel": "VARIANT_QUALITY_MIN_QUAL_INDEL",
    "min_qual_over_depth": "VARIANT_QUALITY_MIN_QUAL_OVER_DEPTH",
    "min_af": "VARIANT_QUALITY_MIN_AF",
    "min_mqm": "VARIANT_QUALITY_MIN_MQM",
}


class VcfNormalisationOutput(BaseOutput):
    vcf: Path = Field(..., description="Normalized VCF file")


class VariantContextFilterOutput(BaseOutput):
    vcf: Path = Field(..., description="VCF after local-context variant filtering")


class VcfPassFilterOutput(BaseOutput):
    vcf: Path = Field(..., description="VCF containing only PASS variants")


class VcfToTabOutput(BaseOutput):
    tab: Path = Field(..., description="Tab-delimited variant table derived from a VCF")


class VcfToTab(BaseStage):
    vcf: Path = Field(
        ..., description="Input VCF file to convert into a tab-delimited table"
    )

    _dependencies = [bcftools]

    @property
    def output(self) -> VcfToTabOutput:
        return VcfToTabOutput(tab=Path(f"{self.prefix}.tab"))

    def create_commands(self, ctx) -> List:
        split_bcsq_awk = (
            "BEGIN {"
            'FS=OFS="\t"; '
            'print "CHROM","POS","TYPE","REF","ALT","Consequence","gene","transcript","biotype","strand","amino_acid_change","dna_change"'
            "} "
            '$5 == "<DEL>" { next } '
            "{"
            'selected=""; '
            'split($6, annotations, ","); '
            "for (i = 1; i <= length(annotations); i++) { "
            'if (annotations[i] != "" && annotations[i] != "." && annotations[i] !~ /^@/) { selected=annotations[i]; break } '
            "} "
            'split(selected, bcsq, "\\|"); '
            'for (i = 1; i <= 7; i++) { if (!(i in bcsq)) bcsq[i]="" } '
            "print $1,$2,$3,$4,$5,bcsq[1],bcsq[2],bcsq[3],bcsq[4],bcsq[5],bcsq[6],bcsq[7]"
            "}"
        )
        return [
            self.shell_pipe(
                commands=[
                    self.shell_cmd(
                        [
                            "bcftools",
                            "query",
                            "--allow-undef-tags",
                            "-f",
                            "%CHROM\\t%POS\\t%TYPE\\t%REF\\t%ALT\\t%INFO/BCSQ\\n",
                            str(self.vcf),
                        ],
                        description="Query variant records and consequence annotations from VCF",
                    ),
                    self.shell_cmd(
                        ["awk", split_bcsq_awk],
                        description="Split BCSQ annotations into tab-delimited consequence columns",
                    ),
                ],
                description="Convert VCF records into a tab-delimited table with split BCSQ annotations",
                output_file=self.output.tab,
            )
        ]


class CollapseDiploidGenotypesOutput(BaseOutput):
    vcf: Path = Field(
        ..., description="VCF with diploid genotypes collapsed to haploid genotypes"
    )


class CollapseDiploidGenotypes(BaseStage):
    vcf: Path = Field(
        ..., description="Input VCF file whose GT field should be collapsed"
    )

    @property
    def output(self) -> CollapseDiploidGenotypesOutput:
        return CollapseDiploidGenotypesOutput(vcf=Path(f"{self.prefix}.haploid.vcf"))

    def create_commands(self, ctx) -> List:
        return [
            self.python_cmd(
                func=self.collapse_genotypes,
                args=[self.vcf, self.output.vcf],
                description="Collapse diploid genotypes to haploid genotypes",
            )
        ]

    @staticmethod
    def _collapse_gt(gt: str) -> str:
        if gt in HOM_REF_GT:
            return "0"
        if gt in HOM_ALT_GT:
            return "1"
        if gt in HET_GT:
            return "."
        # return unmodified if GT is missing or in an unexpected format
        # this may break downstream stages that expect haploid GTs
        return gt

    @classmethod
    def collapse_genotypes(cls, input_vcf: Path, output_vcf: Path) -> None:
        with (
            open(input_vcf, "r", encoding="utf-8") as in_handle,
            open(output_vcf, "w", encoding="utf-8") as out_handle,
        ):
            for raw_line in in_handle:
                if raw_line.startswith("#"):
                    out_handle.write(raw_line)
                    continue

                stripped = raw_line.rstrip("\n")
                if not stripped:
                    out_handle.write(raw_line)
                    continue

                fields = stripped.split("\t")
                if len(fields) < 10:
                    out_handle.write(raw_line)
                    continue

                format_fields = fields[8].split(":")
                try:
                    gt_index = format_fields.index("GT")
                except ValueError:
                    out_handle.write(raw_line)
                    continue

                for sample_index in range(9, len(fields)):
                    sample_fields = fields[sample_index].split(":")
                    if gt_index >= len(sample_fields):
                        continue
                    sample_fields[gt_index] = cls._collapse_gt(sample_fields[gt_index])
                    fields[sample_index] = ":".join(sample_fields)

                out_handle.write("\t".join(fields) + "\n")


class VcfPassFilter(BaseStage):
    vcf: Path = Field(..., description="Input VCF file to subset to PASS variants")
    no_insertions: bool = Field(
        False, description="Remove insertions from the output VCF"
    )

    _dependencies = [bcftools]

    @property
    def output(self) -> VcfPassFilterOutput:
        return VcfPassFilterOutput(vcf=Path(f"{self.prefix}.pass.vcf"))

    def create_commands(self, ctx) -> List:
        cmd = ["bcftools", "view", "-f", "PASS", str(self.vcf)]
        if self.no_insertions:
            # Exclude insertions while retaining deletions, including symbolic DEL blocks.
            cmd.extend(["-i", '(strlen(ALT)<=strlen(REF) || ALT="<DEL>")'])
        return [
            self.shell_cmd(
                cmd,
                description="Filter VCF to PASS variants only",
                output_file=self.output.vcf,
            )
        ]


class VcfConsensusFilterOutput(BaseOutput):
    vcf: Path = Field(..., description="VCF with the records the consensus step applies")


class VcfConsensusFilter(BaseStage):
    """Subset a VCF to the records used for consensus calling.

    The consensus applies real PASS variants plus the synthetic ZERODEPTH
    deletion blocks, which are not PASS so that they only appear in the
    all-variant VCF. Low-depth spans and masked/filtered records are handled by
    the later masking stages, so they are dropped here.
    """

    vcf: Path = Field(..., description="Input all-variant VCF")

    _dependencies = [bcftools]

    @property
    def output(self) -> VcfConsensusFilterOutput:
        return VcfConsensusFilterOutput(vcf=Path(f"{self.prefix}.consensus.vcf"))

    def create_commands(self, ctx) -> List:
        return [
            self.shell_cmd(
                [
                    "bcftools",
                    "view",
                    "-i",
                    '(FILTER~"PASS" || FILTER="ZERODEPTH")',
                    str(self.vcf),
                ],
                description="Filter VCF to PASS variants and ZERODEPTH blocks for consensus",
                output_file=self.output.vcf,
            )
        ]


class VcfNormalisation(BaseStage):
    vcf: Path = Field(..., description="Input VCF file to filter")
    reference: Path = Field(..., description="Reference FASTA file")

    _dependencies = [bcftools]

    @property
    def output(self) -> VcfNormalisationOutput:
        filtered_vcf = f"{self.prefix}.filtered.vcf"
        return VcfNormalisationOutput(vcf=filtered_vcf)

    def test_check_if_vcf_has_variants(self):
        """Test that the output VCF file is not empty."""
        vcf_path = self.output.vcf
        with open(vcf_path, "r") as f:
            for line in f:
                if not line.startswith("#"):
                    return  # Found a non-header line, VCF is not empty
        # give warning instead of error as some callers may produce empty VCFs if no variants are found
        logger.warning(
            f"Output VCF file {vcf_path} has no variants (only header lines). Please check if this is expected based on your data and parameters."
        )


class VariantContextFilter(BaseStage):
    """
    Apply caller-independent local-context variant filters to a VCF.
    """

    vcf: Path = Field(..., description="Input VCF")
    max_local_snps: Annotated[
        int,
        EnvVarInt(
            0,
            "VARIANT_CONTEXT_MAX_LOCAL_SNPS",
            description="Maximum SNPs allowed within the local SNP window. 0 disables this filter.",
        ),
    ]
    local_snp_window: Annotated[
        int,
        EnvVarInt(
            0,
            "VARIANT_CONTEXT_LOCAL_SNP_WINDOW",
            description="Reference-base window radius for local SNP density filtering. 0 disables this filter.",
        ),
    ]
    min_snp_distance_to_indel: Annotated[
        int,
        EnvVarInt(
            0,
            "VARIANT_CONTEXT_MIN_SNP_DISTANCE_TO_INDEL",
            description="Minimum reference-base distance required between a SNP and any indel. 0 disables this filter.",
        ),
    ]
    min_snp_distance_to_breakpoint: Annotated[
        int,
        EnvVarInt(
            0,
            "VARIANT_CONTEXT_MIN_SNP_DISTANCE_TO_BREAKPOINT",
            description="Minimum reference-base distance required between a SNP and caller-provided alignment edge distance. 0 disables this filter.",
        ),
    ]

    @property
    def output(self) -> VariantContextFilterOutput:
        return VariantContextFilterOutput(
            vcf=Path(f"{self.prefix}.context.vcf"),
        )

    @property
    def enabled(self) -> bool:
        return (
            (self.max_local_snps > 0 and self.local_snp_window > 0)
            or self.min_snp_distance_to_indel > 0
            or self.min_snp_distance_to_breakpoint > 0
        )

    def create_commands(self, ctx) -> List:
        return [
            self.python_cmd(
                func=filter_variant_context_vcf,
                args=[
                    self.vcf,
                    self.output.vcf,
                    self.max_local_snps,
                    self.local_snp_window,
                    self.min_snp_distance_to_indel,
                    self.min_snp_distance_to_breakpoint,
                ],
                description="Apply variant context filters",
            )
        ]


class VariantQualityFilterOutput(BaseOutput):
    vcf: Path = Field(..., description="VCF after quality-based variant filtering")


class VariantQualityFilter(BaseStage):
    """Apply caller-independent variant quality filters.

    The defaults are the simplified ONT freebayes rules from Ryan Wick's
    bacterial variant-calling study: QUAL/DP >= 8, QUAL >= 40 for SNPs or
    100 for indels, and AF >= 0.6. Callers with different characteristics can
    override the thresholds; a threshold of 0 disables that filter.
    """

    vcf: Path = Field(..., description="Input VCF")
    min_depth: int = Field(
        10, description="Mark variants with depth below this value as LOWDEPTH"
    )
    min_depth_file: Optional[Path] = Field(
        default=None,
        description="File with a dynamically computed minimum depth threshold",
    )
    caller: Optional[str] = Field(
        default=None,
        description="Variant caller used to choose the paper default thresholds",
    )
    platform: Literal["illumina", "ont"] = Field(
        default="ont", description="Read platform used to choose the paper default thresholds"
    )
    min_qual_snp: Annotated[
        float,
        EnvVarFloat(
            40.0,
            "VARIANT_QUALITY_MIN_QUAL_SNP",
            description="Mark SNPs with QUAL below this value as LowQual",
        ),
    ]
    min_qual_indel: Annotated[
        float,
        EnvVarFloat(
            100.0,
            "VARIANT_QUALITY_MIN_QUAL_INDEL",
            description="Mark non-SNP variants with QUAL below this value as LowQual",
        ),
    ]
    min_qual_over_depth: Annotated[
        float,
        EnvVarFloat(
            8.0,
            "VARIANT_QUALITY_MIN_QUAL_OVER_DEPTH",
            description="Mark variants with QUAL/depth below this value as LowQual",
        ),
    ]
    min_af: Annotated[
        float,
        EnvVarFloat(
            0.6,
            "VARIANT_QUALITY_MIN_AF",
            description="Mark variants with allele frequency below this value as LowQual",
        ),
    ]
    min_mqm: Annotated[
        float,
        EnvVarFloat(
            0.0,
            "VARIANT_QUALITY_MIN_MQM",
            description="Mark variants with freebayes MQM below this value as LowQual",
        ),
    ]

    def model_post_init(self, __context) -> None:
        defaults = VARIANT_QUALITY_DEFAULTS.get(
            (self.platform, self.caller or "freebayes")
        )
        if defaults is None:
            return
        for field, value in defaults.items():
            if field in self.model_fields_set:
                continue
            env_name = VARIANT_QUALITY_ENV_VARS[field]
            if not any(name in os.environ for name in candidate_envvar_names(env_name)):
                setattr(self, field, value)

    @property
    def output(self) -> VariantQualityFilterOutput:
        return VariantQualityFilterOutput(vcf=Path(f"{self.prefix}.quality.vcf"))

    @property
    def enabled(self) -> bool:
        return (
            self.min_depth > 0
            or self.min_depth_file is not None
            or any(
                threshold > 0
                for threshold in (
                    self.min_qual_snp,
                    self.min_qual_indel,
                    self.min_qual_over_depth,
                    self.min_af,
                    self.min_mqm,
                )
            )
        )

    def _vcf_header_tags(self) -> set[str]:
        """Return INFO/FORMAT tag names from the input VCF header."""
        tags: set[str] = set()
        try:
            with open(self.vcf, "r", encoding="utf-8") as handle:
                for line in handle:
                    if line.startswith("#CHROM"):
                        break
                    if line.startswith("##INFO=<ID="):
                        tags.add(f"INFO/{line.split('##INFO=<ID=', 1)[1].split(',', 1)[0]}")
                    elif line.startswith("##FORMAT=<ID="):
                        tags.add(f"FMT/{line.split('##FORMAT=<ID=', 1)[1].split(',', 1)[0]}")
        except OSError:
            # The input can be produced by an earlier stage that has not run
            # yet while commands are being inspected (tests or dry runs).
            return set()
        return tags

    @staticmethod
    def _resolve_tag(header_tags: set[str], *candidates: str) -> str | None:
        if not header_tags:
            return candidates[0]
        for candidate in candidates:
            if candidate in header_tags:
                return candidate
        return None

    def _quality_expression(self, header_tags: set[str]) -> str | None:
        conditions: list[str] = []

        snp_qual = self.min_qual_snp
        indel_qual = self.min_qual_indel
        if snp_qual > 0 and indel_qual > 0:
            conditions.append(
                f'((strlen(REF)==1 && strlen(ALT)==1 && QUAL<{snp_qual:g}) || '
                f'(strlen(REF)!=strlen(ALT) && QUAL<{indel_qual:g}))'
            )
        elif snp_qual > 0:
            conditions.append(
                f'(strlen(REF)==1 && strlen(ALT)==1 && QUAL<{snp_qual:g})'
            )
        elif indel_qual > 0:
            conditions.append(
                f'(strlen(REF)!=strlen(ALT) && QUAL<{indel_qual:g})'
            )

        if self.min_qual_over_depth > 0:
            depth_tag = self._resolve_tag(header_tags, "INFO/DP", "FMT/DP")
            if depth_tag is not None:
                conditions.append(
                    f'({depth_tag}>0 && QUAL/{depth_tag}<{self.min_qual_over_depth:g})'
                )

        if self.min_af > 0:
            af_tag = self._resolve_tag(header_tags, "INFO/AF", "FMT/AF")
            if af_tag is not None:
                conditions.append(f'{af_tag}<{self.min_af:g}')

        if self.min_mqm > 0 and (not header_tags or "INFO/MQM" in header_tags):
            conditions.append(f'INFO/MQM<{self.min_mqm:g}')

        return " || ".join(conditions) if conditions else None

    def create_commands(self, ctx) -> List:
        min_depth = resolve_min_depth(self.min_depth, self.min_depth_file)
        expression = self._quality_expression(self._vcf_header_tags())

        commands = []
        input_arg = str(self.vcf)
        if min_depth > 0:
            commands.append(
                self.shell_cmd(
                    [
                        "bcftools",
                        "filter",
                        "-s",
                        "LOWDEPTH",
                        "-m",
                        "+",
                        "-e",
                        f"FMT/DP<{min_depth}",
                        input_arg,
                    ],
                    description=(
                        f"Mark variants with DP<{min_depth} as LOWDEPTH "
                        "and preserve existing FILTER labels"
                    ),
                )
            )
            input_arg = "-"
        if expression is not None:
            commands.append(
                self.shell_cmd(
                    [
                        "bcftools",
                        "filter",
                        "-s",
                        "LowQual",
                        "-m",
                        "+",
                        "-e",
                        expression,
                        input_arg,
                    ],
                    description="Mark variants failing quality thresholds as LowQual",
                )
            )

        if not commands:
            return [
                self.shell_cmd(
                    ["bcftools", "view", str(self.vcf)],
                    description="No applicable quality filters; copy VCF",
                    output_file=self.output.vcf,
                )
            ]

        return [
            self.shell_pipe(
                commands=commands,
                description="Apply depth and quality variant filters",
                output_file=self.output.vcf,
            )
        ]


class VcfNormalisationShort(VcfNormalisation):
    """Normalize and split variants; quality marking is a separate stage."""

    def create_commands(self, ctx) -> List:
        """Constructs the bcftools normalization pipeline."""
        # Build the post-norm filter. We filter AFTER splitting/normalizing and after recomputing TYPE.
        base_filter = " && ".join(['ALT!="*"'])
        ram_gb_param = ["-m", f"{ctx.ram}G"] if ctx.ram else []
        commands = [
            self.shell_cmd(
                ["bcftools", "view", "-Ou", "-i", 'GT="alt"', str(self.vcf)],
                description="Remove non-alt alleles",
            ),
            self.shell_cmd(
                [
                    "bcftools",
                    "norm",
                    "-f",
                    str(self.reference),
                    "--check-ref",
                    "e",
                    "--multiallelics",
                    "-",  # Split multiallelics
                    "-Ou",
                ],
                description="Normalize and split multiallelic variants",
            ),
            self.shell_cmd(
                ["bcftools", "+fill-tags", "-Ou", "-", "--", "-t", "TYPE"],
                description="Recompute TYPE from REF/ALT",
            ),
            self.shell_cmd(
                ["bcftools", "sort", "-Ou", *ram_gb_param], description="Sort VCF"
            ),
            self.shell_cmd(
                ["bcftools", "view", "-Ou", "--include", base_filter, "-"],
                description="Filter variants after normalization and TYPE recomputation",
            ),
            self.shell_cmd(
                [
                    "bcftools",
                    "filter",
                    "-s",
                    "MIXEDSITE",
                    "-m",
                    "+",
                    "-e",
                    MIXED_SITE_GT_FILTER,
                    "-",
                ],
                description="Mark heterozygous 0/1, 1/0, 0|1, and 1|0 genotypes as MIXEDSITE and preserve existing FILTER labels",
            ),
            self.shell_cmd(
                [
                    "awk",
                    '{ if ($0 ~ /^##INFO=<ID=TYPE,/) sub(/Number=\\./, "Number=A"); print }',
                ],
                description="Normalize TYPE header Number=. to Number=A without altering other header fields",
            ),
        ]

        bcftools_pipeline = self.shell_pipe(
            commands=commands,
            description="Normalize, recompute TYPE, filter, and annotate variants",
            output_file=Path(self.output.vcf),
        )
        return [bcftools_pipeline]


class VcfNormalisationAsm(VcfNormalisationShort):
    """Normalize assembly-based VCFs; quality marking is a separate stage."""


class VcfNormalisationLong(VcfNormalisation):
    """Normalize long-read calling VCFs before quality and context filtering.

    This includes reheadering with all reference contigs, removing non-alt
    alleles, normalizing and left-aligning indels, splitting multiallelics,
    dropping excessively long indels, recomputing TYPE, sorting, and marking
    heterozygous sites as MIXEDSITE.
    """

    reference_index: Path = Field(..., description="Reference FASTA index file (.fai)")
    max_indel: int = Field(10000, description="Maximum indel length to keep")

    def create_commands(self, ctx) -> List:
        """Constructs the bcftools pipeline for long-read variant filtering."""
        # Create temp files for contigs and header
        contigs_file = f"{self.prefix}.contigs.txt"
        header_file = f"{self.prefix}.header.txt"

        # Generate contig lines from faidx
        create_contigs_cmd = self.shell_cmd(
            [
                "awk",
                '{print "##contig=<ID="$1",length="$2">"}',
                str(self.reference_index),
            ],
            description="Generate contig lines from reference index",
            output_file=Path(contigs_file),
        )

        # Create new header with all contigs
        # This combines: bcftools view -h | grep -v "^##contig=" | sed -e "3r $contigs"
        create_header_pipeline = self.shell_pipe(
            commands=[
                self.shell_cmd(
                    ["bcftools", "view", "-h", str(self.vcf)],
                    description="Extract VCF header",
                ),
                self.shell_cmd(
                    ["grep", "-v", "^##contig="],
                    description="Drop existing contig headers",
                ),
                self.shell_cmd(
                    ["sed", "-e", f"3r {contigs_file}"],
                    description="Insert all reference contigs into header",
                ),
            ],
            description="Create VCF header with all contigs",
            output_file=Path(header_file),
        )

        # Build the main filtering pipeline
        pipeline_commands = [
            self.shell_cmd(
                ["bcftools", "reheader", "-h", header_file, str(self.vcf)],
                description="Replace VCF header with new header containing all contigs",
            ),
            self.shell_cmd(
                ["bcftools", "view", "-Ou", "-i", 'GT="alt"'],
                description="Remove non-alt alleles",
            ),
            self.shell_cmd(
                [
                    "bcftools",
                    "norm",
                    "-f",
                    str(self.reference),
                    "--check-ref",
                    "e",
                    "--multiallelics",
                    "-",  # split multiallelics
                    "-Ou",
                ],
                description="Normalize and split multiallelic variants",
            ),
            self.shell_cmd(
                [
                    "bcftools",
                    "filter",
                    "-Ou",
                    "-e",
                    f'abs(ILEN)>{self.max_indel} || ALT="*"',
                ],
                description=f"Remove indels longer than {self.max_indel}bp or sites with unobserved alleles",
            ),
            self.shell_cmd(
                ["bcftools", "+fill-tags", "-Ou", "-", "--", "-t", "TYPE"],
                description="Recompute TYPE from REF/ALT",
            ),
            self.shell_cmd(
                ["bcftools", "sort", "-Ou", "-m", str(ctx.ram)], description="Sort VCF"
            ),
            self.shell_cmd(
                ["bcftools", "view", "-Ou", "-i", 'GT="alt"'],
                description="Remove non-alt alleles and output final VCF",
            ),
            self.shell_cmd(
                [
                    "bcftools",
                    "filter",
                    "-s",
                    "MIXEDSITE",
                    "-m",
                    "+",
                    "-e",
                    MIXED_SITE_GT_FILTER,
                    "-",
                ],
                description="Mark heterozygous 0/1, 1/0, 0|1, and 1|0 genotypes as MIXEDSITE and preserve existing FILTER labels",
            ),
        ]

        main_pipeline = self.shell_pipe(
            commands=pipeline_commands,
            description="Long-read variant filtering pipeline",
            output_file=Path(self.output.vcf),
        )

        # Step 4: Cleanup temp files
        cleanup_cmd = self.shell_cmd(
            ["rm", "-f", contigs_file, header_file],
            description="Remove temporary files",
        )

        return [create_contigs_cmd, create_header_pipeline, main_pipeline, cleanup_cmd]


class AddDeletionsToVCFOutput(BaseOutput):
    """Output from the depth region annotation stage."""

    vcf: Path = Field(
        ...,
        description="VCF with zero-depth (deletion) and low-depth (N-mask) region blocks",
    )


class AddDeletionsToVCF(BaseStage):
    """
    Add zero-depth and low-depth regions to a VCF.

    This stage detects contiguous depth==0 (ZERODEPTH) and low-depth
    (LOWDEPTH; 0 < depth < min depth threshold) blocks from the BAM.
    Both kinds are encoded as left-anchored symbolic deletion blocks
    (POS=<anchor base>, ALT="<DEL>", INFO=END/SVLEN), which keeps the REF
    allele a single base instead of the whole region. Regions that start at
    position 1 of a contig have no base to anchor on, so they keep an explicit
    REF sequence, and a region covering a whole contig is emitted as a
    non-standard explicit deletion.
    """

    zero_depth_bed: Path = Field(..., description="BED file with zero-depth regions")
    low_depth_bed: Optional[Path] = Field(
        default=None,
        description="BED file with low-depth regions below the min depth threshold",
    )
    vcf: Path = Field(..., description="Input VCF file")
    reference: Path = Field(..., description="Reference FASTA file")

    @property
    def output(self) -> AddDeletionsToVCFOutput:
        return AddDeletionsToVCFOutput(vcf=Path(f"{self.prefix}.with_del.vcf"))

    def create_commands(self, ctx) -> List:
        """Generate depth BEDs and merge symbolic deletion blocks into VCF."""
        return [
            self.python_cmd(
                func=self._merge_depth_deletions_into_vcf,
                args=[
                    self.vcf,
                    self.zero_depth_bed,
                    self.low_depth_bed,
                    self.output.vcf,
                    self.reference,
                ],
                description="Add zero-depth deletion and low-depth N-mask blocks to VCF",
            ),
        ]

    @staticmethod
    def _extract_info_int(info_field: str, key: str):
        match = re.search(rf"(?:^|;){re.escape(key)}=([0-9]+)(?:;|$)", info_field)
        if not match:
            return None
        try:
            return int(match.group(1))
        except ValueError:
            return None

    @staticmethod
    def _existing_deletion_keys(
        chrom: str, pos: int, ref: str, alt: str, info_field: str
    ) -> set[tuple[str, int, int]]:
        keys: set[tuple[str, int, int]] = set()

        if alt == "<DEL>" or "SVTYPE=DEL" in info_field:
            end_pos = AddDeletionsToVCF._extract_info_int(info_field, "END")
            if end_pos is not None:
                keys.add((chrom, pos, end_pos))

        if not ref or ref == ".":
            return keys

        for alt_allele in alt.split(","):
            if not alt_allele or alt_allele in {".", "*"}:
                continue
            if alt_allele.startswith("<") and alt_allele.endswith(">"):
                continue
            if "[" in alt_allele or "]" in alt_allele:
                continue

            alt_seq = "" if alt_allele == "-" else alt_allele
            if len(ref) <= len(alt_seq):
                continue
            if not ref.startswith(alt_seq):
                continue

            end_pos = pos + (len(ref) - len(alt_seq))
            keys.add((chrom, pos, end_pos))

        return keys

    @staticmethod
    def _variant_interval(
        pos: int, ref: str, info_field: str, alt: str
    ) -> tuple[int, int]:
        start = pos
        end = pos

        if ref and ref != ".":
            end = pos + max(len(ref), 1) - 1

        if alt == "<DEL>" or "SVTYPE=DEL" in info_field:
            info_end = AddDeletionsToVCF._extract_info_int(info_field, "END")
            if info_end is not None:
                end = max(end, info_end)

        return (start, end)

    @staticmethod
    def _intervals_overlap(start_a: int, end_a: int, start_b: int, end_b: int) -> bool:
        return start_a <= end_b and start_b <= end_a

    @staticmethod
    def _overlaps_any_interval(
        chrom: str,
        start: int,
        end: int,
        occupied_intervals: dict[str, list[tuple[int, int]]],
    ) -> bool:
        for existing_start, existing_end in occupied_intervals.get(chrom, []):
            if AddDeletionsToVCF._intervals_overlap(
                start, end, existing_start, existing_end
            ):
                return True
        return False

    @staticmethod
    def _load_reference_sequences(reference_fasta: Path) -> dict[str, str]:
        sequences: dict[str, str] = {}
        current_name: str | None = None
        current_chunks: list[str] = []

        with open(reference_fasta, "r") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_name is not None:
                        sequences[current_name] = "".join(current_chunks).upper()
                    current_name = line[1:].split()[0]
                    current_chunks = []
                    continue
                if current_name is not None:
                    current_chunks.append(line)

        if current_name is not None:
            sequences[current_name] = "".join(current_chunks).upper()

        return sequences

    @staticmethod
    def _merge_depth_deletions_into_vcf(
        input_vcf: Path,
        zero_depth_bed: Path,
        low_depth_bed: Optional[Path],
        output_vcf: Path,
        reference_fasta: Path,
    ) -> None:
        meta_lines: List[str] = []
        chrom_line = ""
        variant_rows: List[tuple[str, int, int, str]] = []
        contig_order: list[str] = []
        contig_rank: dict[str, int] = {}
        has_alt_del = False
        has_info_end = False
        has_info_svtype = False
        has_info_svlen = False
        has_info_type = False
        has_info_zd = False
        has_info_ld = False
        has_filter_zerodepth = False
        has_filter_lowdepth_span = False
        sample_count = 0
        reference_sequences = AddDeletionsToVCF._load_reference_sequences(
            reference_fasta
        )

        existing_del_keys: set[tuple[str, int, int]] = set()
        occupied_intervals: dict[str, list[tuple[int, int]]] = {}

        with open(input_vcf, "r") as handle:
            record_index = 0
            for raw_line in handle:
                if raw_line.startswith("##"):
                    meta_lines.append(raw_line)
                    if raw_line.startswith("##contig=<ID="):
                        contig_id = (
                            raw_line.split("##contig=<ID=", 1)[1]
                            .split(",", 1)[0]
                            .split(">", 1)[0]
                        )
                        if contig_id not in contig_rank:
                            contig_rank[contig_id] = len(contig_order)
                            contig_order.append(contig_id)
                    if raw_line.startswith("##ALT=<ID=DEL"):
                        has_alt_del = True
                    if raw_line.startswith("##INFO=<ID=END"):
                        has_info_end = True
                    if raw_line.startswith("##INFO=<ID=SVTYPE"):
                        has_info_svtype = True
                    if raw_line.startswith("##INFO=<ID=SVLEN"):
                        has_info_svlen = True
                    if raw_line.startswith("##INFO=<ID=TYPE"):
                        has_info_type = True
                    if raw_line.startswith("##INFO=<ID=ZERODEPTH"):
                        has_info_zd = True
                    if raw_line.startswith("##INFO=<ID=LOWDEPTH"):
                        has_info_ld = True
                    if raw_line.startswith("##FILTER=<ID=ZERODEPTH"):
                        has_filter_zerodepth = True
                    if raw_line.startswith("##FILTER=<ID=LOWDEPTHSPAN"):
                        has_filter_lowdepth_span = True
                    continue

                if raw_line.startswith("#CHROM"):
                    chrom_line = raw_line
                    chrom_fields = raw_line.rstrip("\n").split("\t")
                    if len(chrom_fields) > 9:
                        sample_count = len(chrom_fields) - 9
                    continue

                stripped = raw_line.rstrip("\n")
                if not stripped:
                    continue

                cols = stripped.split("\t")
                if len(cols) < 8:
                    continue
                chrom = cols[0]
                try:
                    pos = int(cols[1])
                except ValueError:
                    continue

                ref = cols[3]
                alt = cols[4]
                info_field = cols[7]
                existing_del_keys.update(
                    AddDeletionsToVCF._existing_deletion_keys(
                        chrom, pos, ref, alt, info_field
                    )
                )
                interval_start, interval_end = AddDeletionsToVCF._variant_interval(
                    pos, ref, info_field, alt
                )
                occupied_intervals.setdefault(chrom, []).append(
                    (interval_start, interval_end)
                )

                variant_rows.append((chrom, pos, record_index, stripped))
                record_index += 1

        if not chrom_line:
            raise ValueError(f"Input VCF has no #CHROM header line: {input_vcf}")

        if not has_alt_del:
            meta_lines.append('##ALT=<ID=DEL,Description="Deletion">\n')
        if not has_info_end:
            meta_lines.append(
                '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">\n'
            )
        if not has_info_svtype:
            meta_lines.append(
                '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
            )
        if not has_info_svlen:
            meta_lines.append(
                '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">\n'
            )
        if not has_info_type:
            meta_lines.append(
                '##INFO=<ID=TYPE,Number=A,Type=String,Description="Allele type">\n'
            )
        if not has_info_zd:
            meta_lines.append(
                '##INFO=<ID=ZERODEPTH,Number=0,Type=Flag,Description="Constructed from a zero-depth alignment interval with no reads spanning the gap">\n'
            )
        if not has_filter_zerodepth:
            meta_lines.append(
                '##FILTER=<ID=ZERODEPTH,Description="Synthetic zero-depth deletion block">\n'
            )
        if low_depth_bed is not None and not has_info_ld:
            meta_lines.append(
                '##INFO=<ID=LOWDEPTH,Number=0,Type=Flag,Description="Constructed from a low-depth alignment interval below the minimum depth threshold">\n'
            )
        if low_depth_bed is not None and not has_filter_lowdepth_span:
            meta_lines.append(
                '##FILTER=<ID=LOWDEPTHSPAN,Description="Low depth span">\n'
            )

        added_index = len(variant_rows)
        del_index = 0
        ld_index = 0
        beds: List[tuple[Path, str]] = [(zero_depth_bed, "ZERODEPTH")]
        if low_depth_bed is not None:
            beds.append((low_depth_bed, "LOWDEPTH"))

        for bed_path, info_flag in beds:
            with open(bed_path, "r") as bed_handle:
                for bed_line in bed_handle:
                    fields = bed_line.rstrip("\n").split("\t")
                    if len(fields) < 3:
                        continue
                    chrom = fields[0]
                    try:
                        start = int(fields[1])
                        end = int(fields[2])
                    except ValueError:
                        continue

                    if end <= start:
                        continue

                    ref_seq = reference_sequences.get(chrom)
                    if ref_seq is None:
                        raise ValueError(
                            f"Contig '{chrom}' not found in reference FASTA: {reference_fasta}"
                        )

                    if start == 0:
                        # There is no base before position 1 to anchor a symbolic block on, so
                        # contig-start regions keep an explicit REF sequence: POS=1,
                        # REF=<region bases>, ALT="-".
                        pos = 1
                        end_pos = end
                        span_start = 1
                        alt_allele = "-"
                        if end >= len(ref_seq):
                            # A complete contig region has no anchor at either end. Emit a
                            # non-standard explicit deletion over the whole contig so downstream
                            # consensus generation can still remove the sequence instead of aborting.
                            ref_allele = ref_seq
                            svlen = -len(ref_seq)
                            logger.warning(
                                f"Encoding whole-contig deletion for '{chrom}' without an anchor: "
                                f"POS={pos}, REF=<len {len(ref_allele)}>, ALT={alt_allele}, END={end_pos}, SVLEN={svlen}. "
                                f"This is not strict VCF, but preserves deletion semantics for consensus generation."
                            )
                        else:
                            ref_allele = ref_seq[:end]
                            svlen = -end
                            logger.warning(
                                f"Encoding contig-start deletion for '{chrom}' with an explicit REF sequence: "
                                f"POS={pos}, REF=<len {len(ref_allele)}>, ALT={alt_allele}, END={end_pos}, SVLEN={svlen}. "
                                f"A symbolic <DEL> block needs a base before the region to anchor on. "
                                f"Please ensure your downstream tools can handle this encoding."
                            )
                    else:
                        # BED is 0-based half-open [start, end), covering 1-based positions start+1..end.
                        # Both kinds are left-anchored symbolic <DEL> blocks: POS is the base
                        # before the region and bcftools consensus removes POS+1..END. Keeping the
                        # block symbolic means REF holds a single base instead of the whole region,
                        # which keeps the VCF small.
                        pos = start
                        end_pos = end
                        span_start = pos + 1
                        ref_allele = ref_seq[pos - 1]
                        alt_allele = "<DEL>"
                        svlen = -(end_pos - pos)

                    key = (chrom, span_start, end_pos)
                    if key in existing_del_keys:
                        continue
                    # ZERODEPTH blocks are skipped when they overlap a called variant;
                    # LOWDEPTH spans instead cover (span) them so the full low-depth
                    # region is N-masked when the FASTA is rebuilt from the VCF.
                    # Intervals use the bases the block removes, not the anchor base at POS.
                    if (
                        info_flag == "ZERODEPTH"
                        and AddDeletionsToVCF._overlaps_any_interval(
                            chrom, span_start, end_pos, occupied_intervals
                        )
                    ):
                        logger.debug(
                            f"Skipping synthetic zero-depth DEL at {chrom}:{span_start}-{end_pos} because it overlaps an existing VCF variant"
                        )
                        continue
                    existing_del_keys.add(key)
                    occupied_intervals.setdefault(chrom, []).append(
                        (span_start, end_pos)
                    )

                    if info_flag == "ZERODEPTH":
                        del_index += 1
                        variant_id = f"DEL_{del_index}"
                        info = (
                            "TYPE=INDEL;"
                            f"ZERODEPTH;SVTYPE=DEL;END={end_pos};SVLEN={svlen}"
                        )
                        # Not PASS: zero-depth blocks are synthetic and only belong to
                        # the all-VCF, like the low-depth spans.
                        filter_label = "ZERODEPTH"
                    else:
                        ld_index += 1
                        variant_id = f"LOWDEPTH_{ld_index}"
                        info = (
                            "TYPE=LOWDEPTH;"
                            f"LOWDEPTH;SVTYPE=DEL;END={end_pos};SVLEN={svlen}"
                        )
                        filter_label = "LOWDEPTHSPAN"

                    base_cols = [
                        chrom,
                        str(pos),
                        variant_id,
                        ref_allele,
                        alt_allele,
                        ".",
                        filter_label,
                        info,
                    ]

                    if sample_count > 0:
                        base_cols.extend(["GT", *(["1/1"] * sample_count)])

                    line = "\t".join(base_cols)
                    # A symbolic block is anchored on the base before the region it removes,
                    # and that base can carry a real variant. Sorting blocks after the records
                    # already read from the VCF keeps such variants (first-seen-wins in
                    # bcftools consensus), while variants inside a span still follow it.
                    variant_rows.append((chrom, pos, added_index, line))
                    added_index += 1

        unknown_rank = len(contig_rank)

        def sort_key(row: tuple[str, int, int, str]):
            chrom, pos, idx, _ = row
            rank = contig_rank.get(chrom, unknown_rank)
            chrom_tiebreak = "" if chrom in contig_rank else chrom
            return (rank, chrom_tiebreak, pos, idx)

        variant_rows.sort(key=sort_key)

        with open(output_vcf, "w") as out:
            out.writelines(meta_lines)
            out.write(chrom_line)
            for _, _, _, variant_line in variant_rows:
                out.write(f"{variant_line}\n")
