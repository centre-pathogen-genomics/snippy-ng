from pathlib import Path

from snippy_ng.context import Context
from snippy_ng.stages.vcf import MIXED_SITE_GT_FILTER
from snippy_ng.stages.vcf import VariantContextFilter
from snippy_ng.stages.vcf import VariantQualityFilter
from snippy_ng.utils.vcf import filter_variant_context_vcf
from snippy_ng.stages.vcf import CollapseDiploidGenotypes
from snippy_ng.stages.vcf import VcfNormalisationLong
from snippy_ng.stages.vcf import VcfNormalisationShort
from snippy_ng.stages.vcf import VcfToTab
from snippy_ng.stages.vcf import VcfConsensusFilter


def _records(vcf: Path) -> list[list[str]]:
    return [
        line.strip().split("\t")
        for line in vcf.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]


def test_variant_context_filter_marks_local_snp_clusters_lowqual(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t2\t.\tC\tT\t60\t.\t.",
                "chr1\t6\t.\tC\tT\t60\t.\t.",
                "chr1\t10\t.\tC\tT\t60\t.\t.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    output_vcf = tmp_path / "output.vcf"

    filter_variant_context_vcf(
        input_vcf,
        output_vcf,
        max_local_snps=1,
        local_snp_window=5,
    )

    records = _records(output_vcf)
    assert len(records) == 3
    assert all(record[6] == "LowQual" for record in records)
    assert all(
        "CONTEXT_LOWQUAL_REASON=LOCAL_SNP_CLUSTER" in record[7] for record in records
    )


def test_variant_context_filter_marks_snps_near_indels_lowqual(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t10\t.\tA\tT\t60\t.\t.",
                "chr1\t15\t.\tAC\tA\t60\t.\t.",
                "chr1\t50\t.\tG\tC\t60\t.\t.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    output_vcf = tmp_path / "output.vcf"

    filter_variant_context_vcf(
        input_vcf,
        output_vcf,
        min_snp_distance_to_indel=10,
    )

    records = _records(output_vcf)
    assert [record[:5] for record in records] == [
        ["chr1", "10", ".", "A", "T"],
        ["chr1", "15", ".", "AC", "A"],
        ["chr1", "50", ".", "G", "C"],
    ]
    assert records[0][6] == "LowQual"
    assert "CONTEXT_LOWQUAL_REASON=NEAR_INDEL" in records[0][7]
    assert records[1][6] == "."
    assert records[2][6] == "."


def test_variant_context_filter_marks_snps_near_alignment_edges_lowqual(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t10\t.\tA\tT\t60\t.\tMUMMER_EDGE_DIST=1",
                "chr1\t50\t.\tG\tC\t60\t.\tMUMMER_EDGE_DIST=25",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    output_vcf = tmp_path / "output.vcf"

    filter_variant_context_vcf(
        input_vcf,
        output_vcf,
        min_snp_distance_to_breakpoint=10,
    )

    records = _records(output_vcf)
    assert [record[:5] for record in records] == [
        ["chr1", "10", ".", "A", "T"],
        ["chr1", "50", ".", "G", "C"],
    ]
    assert records[0][6] == "LowQual"
    assert "CONTEXT_LOWQUAL_REASON=NEAR_ALIGNMENT_EDGE" in records[0][7]
    assert records[1][6] == "."


def test_variant_context_filter_does_not_duplicate_existing_headers(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##FILTER=<ID=LowQual,Description="Existing caller filter">',
                '##INFO=<ID=CONTEXT_LOWQUAL_REASON,Number=.,Type=String,Description="Existing context reasons">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t10\t.\tA\tT\t60\t.\t.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    output_vcf = tmp_path / "output.vcf"

    filter_variant_context_vcf(input_vcf, output_vcf)

    headers = [
        line
        for line in output_vcf.read_text(encoding="utf-8").splitlines()
        if line.startswith("##")
    ]
    assert sum(line.startswith("##FILTER=<ID=LowQual,") for line in headers) == 1
    assert (
        sum(line.startswith("##INFO=<ID=CONTEXT_LOWQUAL_REASON,") for line in headers)
        == 1
    )


def test_variant_context_filter_does_nothing_when_all_filters_are_disabled(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##FILTER=<ID=LowQual,Description="Low-quality variant call based on local context">',
                '##INFO=<ID=CONTEXT_LOWQUAL_REASON,Number=.,Type=String,Description="Context reasons this variant was marked LowQual">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t10\t.\tA\tT\t60\t.\t.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    output_vcf = tmp_path / "output.vcf"
    stage = VariantContextFilter(
        vcf=input_vcf,
        max_local_snps=0,
        local_snp_window=0,
        min_snp_distance_to_indel=0,
        min_snp_distance_to_breakpoint=0,
    )

    assert stage.enabled is False
    filter_variant_context_vcf(input_vcf, output_vcf)
    assert output_vcf.read_text(encoding="utf-8") == input_vcf.read_text(
        encoding="utf-8"
    )


def test_variant_context_filter_is_enabled_when_a_rule_is_configured(tmp_path):
    stage = VariantContextFilter(
        vcf=tmp_path / "input.vcf",
        min_snp_distance_to_indel=10,
    )

    assert stage.enabled is True


def test_vcf_to_tab_uses_bcftools_query_with_simple_default_columns():
    stage = VcfToTab(
        vcf=Path("sample.vcf"),
        prefix="snps",
    )

    commands = stage.create_commands(Context())

    assert len(commands) == 1
    assert commands[0].processes[0].command == [
        "bcftools",
        "query",
        "--allow-undef-tags",
        "-f",
        "%CHROM\\t%POS\\t%TYPE\\t%REF\\t%ALT\\t%INFO/BCSQ\\n",
        "sample.vcf",
    ]
    assert commands[0].processes[1].command[0] == "awk"
    assert (
        'print "CHROM","POS","TYPE","REF","ALT","Consequence","gene","transcript","biotype","strand","amino_acid_change","dna_change"'
        in commands[0].processes[1].command[1]
    )
    assert 'split(selected, bcsq, "\\|")' in commands[0].processes[1].command[1]
    assert commands[0].output_file == Path("snps.tab")


def test_vcf_normalisation_short_marks_heterozygous_sites_as_mixedsite():
    stage = VcfNormalisationShort(
        vcf=Path("calls.vcf"),
        reference=Path("ref.fa"),
        prefix="snps",
    )

    commands = stage.create_commands(Context(ram=4))

    mixed_site_cmd = commands[0].processes[-2]
    assert mixed_site_cmd.command == [
        "bcftools",
        "filter",
        "-s",
        "MIXEDSITE",
        "-m",
        "+",
        "-e",
        MIXED_SITE_GT_FILTER,
        "-",
    ]


def test_vcf_normalisation_short_splits_multiallelic_sites_before_collapse():
    stage = VcfNormalisationShort(
        vcf=Path("calls.vcf"),
        reference=Path("ref.fa"),
        prefix="snps",
    )

    commands = stage.create_commands(Context(ram=4))

    norm_cmd = commands[0].processes[1]
    assert norm_cmd.command == [
        "bcftools",
        "norm",
        "-f",
        "ref.fa",
        "--check-ref",
        "e",
        "--multiallelics",
        "-",
        "-Ou",
    ]


def test_vcf_normalisation_long_marks_heterozygous_sites_as_mixedsite():
    stage = VcfNormalisationLong(
        vcf=Path("calls.vcf"),
        reference=Path("ref.fa"),
        reference_index=Path("ref.fa.fai"),
        prefix="snps",
    )

    commands = stage.create_commands(Context(ram=4))

    mixed_site_cmd = commands[2].processes[-1]
    assert mixed_site_cmd.command == [
        "bcftools",
        "filter",
        "-s",
        "MIXEDSITE",
        "-m",
        "+",
        "-e",
        MIXED_SITE_GT_FILTER,
        "-",
    ]


def test_vcf_normalisation_long_splits_multiallelic_sites_before_collapse():
    stage = VcfNormalisationLong(
        vcf=Path("calls.vcf"),
        reference=Path("ref.fa"),
        reference_index=Path("ref.fa.fai"),
        prefix="snps",
    )

    commands = stage.create_commands(Context(ram=4))

    norm_cmd = commands[2].processes[2]
    assert norm_cmd.command == [
        "bcftools",
        "norm",
        "-f",
        "ref.fa",
        "--check-ref",
        "e",
        "--multiallelics",
        "-",
        "-Ou",
    ]


def test_collapse_diploid_genotypes_rewrites_gt_field(tmp_path):
    input_vcf = tmp_path / "input.vcf"
    output_vcf = tmp_path / "output.vcf"
    input_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample",
                "chr1\t10\t.\tA\tG\t60\tPASS\t.\tGT:DP\t1/1:12",
                "chr1\t11\t.\tA\tG\t60\tPASS\t.\tGT:DP\t0/1:9",
                "chr1\t12\t.\tA\tG\t60\tPASS\t.\tGT:DP\t0/0:10",
                "chr1\t13\t.\tA\tG\t60\tPASS\t.\tGT:DP\t1|1:7",
                "chr1\t14\t.\tA\tG\t60\tPASS\t.\tGT:DP\t1|0:5",
                "chr1\t15\t.\tA\tG\t60\tPASS\t.\tGT:DP\t0|0:3",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    CollapseDiploidGenotypes.collapse_genotypes(input_vcf, output_vcf)

    records = _records(output_vcf)
    assert records[0][9] == "1:12"
    assert records[1][9] == ".:9"
    assert records[2][9] == "0:10"
    assert records[3][9] == "1:7"
    assert records[4][9] == ".:5"
    assert records[5][9] == "0:3"


def test_variant_quality_filter_uses_dynamic_min_depth_file(tmp_path):
    threshold = tmp_path / "threshold.txt"
    threshold.write_text("150\n")

    stage = VariantQualityFilter(
        vcf=Path("calls.vcf"),
        prefix="snps",
        min_depth=10,
        min_depth_file=threshold,
    )

    commands = stage.create_commands(Context())

    low_depth_cmd = commands[0].processes[0]
    assert low_depth_cmd.command == [
        "bcftools",
        "filter",
        "-s",
        "LOWDEPTH",
        "-m",
        "+",
        "-e",
        "FMT/DP<150",
        "calls.vcf",
    ]


def test_vcf_consensus_filter_keeps_pass_and_zero_depth_only():
    stage = VcfConsensusFilter(vcf=Path("snippy.all.vcf"), prefix="snippy")

    commands = stage.create_commands(Context())

    assert len(commands) == 1
    assert commands[0].command == [
        "bcftools",
        "view",
        "-i",
        '(FILTER~"PASS" || FILTER="ZERODEPTH")',
        "snippy.all.vcf",
    ]
    assert commands[0].output_file == Path("snippy.consensus.vcf")
    assert stage.output.vcf == Path("snippy.consensus.vcf")


def test_variant_quality_filter_builds_bcftools_expression(tmp_path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
                '##INFO=<ID=MQM,Number=1,Type=Float,Description="MQM">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr1\t10\t.\tA\tG\t60\tPASS\tDP=10;AF=0.9;MQM=60",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    stage = VariantQualityFilter(vcf=vcf, prefix="snps", min_mqm=50, min_depth=0)
    commands = stage.create_commands(Context())

    assert len(commands) == 1
    command = commands[0].processes[0].command
    assert command[:7] == ["bcftools", "filter", "-s", "LowQual", "-m", "+", "-e"]
    expression = command[7]
    assert "QUAL<40" in expression
    assert "QUAL<100" in expression
    assert "INFO/DP>0 && QUAL/INFO/DP<8" in expression
    assert "INFO/AF<0.6" in expression
    assert "INFO/MQM<50" in expression
    assert commands[0].output_file == Path("snps.quality.vcf")


def test_variant_quality_filter_uses_format_tags_when_info_tags_absent(tmp_path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts",
                "chr1\t10\t.\tA\tG\t60\tPASS\t.\tGT:DP:AF\t1/1:10:0.9",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    stage = VariantQualityFilter(
        vcf=vcf,
        prefix="snps",
        min_qual_snp=15,
        min_qual_indel=15,
        min_qual_over_depth=8,
        min_af=0.5,
        min_depth=0,
    )
    expression = stage.create_commands(Context())[0].processes[0].command[7]

    assert "FMT/DP>0 && QUAL/FMT/DP<8" in expression
    assert "FMT/AF<0.5" in expression


def test_variant_quality_filter_uses_paper_defaults():
    stage = VariantQualityFilter(vcf=Path("calls.vcf"), prefix="snps")

    assert stage.min_qual_snp == 40
    assert stage.min_qual_indel == 100
    assert stage.min_qual_over_depth == 8
    assert stage.min_af == 0.6
    assert stage.output.vcf == Path("snps.quality.vcf")
    assert stage.enabled is True


def _clear_variant_quality_env(monkeypatch):
    for name in (
        "MIN_QUAL_SNP",
        "MIN_QUAL_INDEL",
        "MIN_QUAL_OVER_DEPTH",
        "MIN_AF",
        "MIN_MQM",
    ):
        monkeypatch.delenv(f"SNIPPY_NG_VARIANT_QUALITY_{name}", raising=False)


def test_variant_quality_filter_uses_caller_defaults(monkeypatch):
    _clear_variant_quality_env(monkeypatch)

    clair3 = VariantQualityFilter(
        vcf=Path("calls.vcf"), prefix="snps", caller="clair3", platform="ont"
    )
    assert clair3.min_qual_snp == 15
    assert clair3.min_qual_indel == 15
    assert clair3.min_qual_over_depth == 0
    assert clair3.min_af == 0.5

    illumina = VariantQualityFilter(
        vcf=Path("calls.vcf"), prefix="snps", caller="freebayes", platform="illumina"
    )
    assert illumina.min_qual_snp == 60
    assert illumina.min_qual_over_depth == 15
    assert illumina.min_mqm == 50


def test_variant_quality_filter_envvar_overrides_caller_default(monkeypatch):
    _clear_variant_quality_env(monkeypatch)
    monkeypatch.setenv("SNIPPY_NG_VARIANT_QUALITY_MIN_QUAL_SNP", "22")

    stage = VariantQualityFilter(
        vcf=Path("calls.vcf"), prefix="snps", caller="clair3", platform="ont"
    )

    assert stage.min_qual_snp == 22
    assert stage.min_qual_indel == 15
