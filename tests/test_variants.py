import pytest

from bioseq.variants import (
    Variant,
    VariantError,
    parse_variants,
    read_variants,
    substitution_class,
    variant_type,
)

CSV = """chrom,pos,ref,alt,af
chr1,100,A,G,0.25
chr1,200,C,T,0.10
chr2,50,A,C,0.40
chr3,10,AT,A,0.05
chr3,20,A,ATG,0.01
"""


def test_parse_basic() -> None:
    variants = parse_variants(CSV)
    assert len(variants) == 5
    assert variants[0] == Variant("chr1", 100, "A", "G", {"af": "0.25"})
    assert variants[3].ref == "AT" and variants[3].alt == "A"


def test_extra_columns_go_to_info() -> None:
    variants = parse_variants(CSV)
    assert variants[0].info["af"] == "0.25"


def test_headers_are_case_insensitive() -> None:
    variants = parse_variants("CHROM,POS,REF,ALT\nchr1,5,A,T\n")
    assert variants[0].chrom == "chr1"
    assert variants[0].pos == 5


def test_tab_delimiter() -> None:
    variants = parse_variants("chrom\tpos\tref\talt\nchr1\t7\tA\tG\n", delimiter="\t")
    assert variants[0].pos == 7


def test_missing_column_raises() -> None:
    with pytest.raises(VariantError):
        parse_variants("chrom,pos,ref\nchr1,1,A\n")


def test_bad_position_raises() -> None:
    with pytest.raises(VariantError):
        parse_variants("chrom,pos,ref,alt\nchr1,x,A,G\n")
    with pytest.raises(VariantError):
        parse_variants("chrom,pos,ref,alt\nchr1,0,A,G\n")


def test_invalid_allele_raises() -> None:
    with pytest.raises(VariantError):
        parse_variants("chrom,pos,ref,alt\nchr1,1,A,Z\n")
    with pytest.raises(VariantError):
        parse_variants("chrom,pos,ref,alt\nchr1,1,,G\n")


def test_variant_type() -> None:
    assert variant_type(Variant("c", 1, "A", "G")) == "snp"
    assert variant_type(Variant("c", 1, "A", "ATG")) == "insertion"
    assert variant_type(Variant("c", 1, "AT", "A")) == "deletion"
    assert variant_type(Variant("c", 1, "AT", "GC")) == "mnv"


def test_substitution_class() -> None:
    assert substitution_class(Variant("c", 1, "A", "G")) == "transition"
    assert substitution_class(Variant("c", 1, "C", "T")) == "transition"
    assert substitution_class(Variant("c", 1, "A", "C")) == "transversion"
    assert substitution_class(Variant("c", 1, "A", "T")) == "transversion"
    assert substitution_class(Variant("c", 1, "AT", "A")) is None
    assert substitution_class(Variant("c", 1, "A", "A")) is None


def test_file_io(tmp_path) -> None:
    path = tmp_path / "variants.csv"
    path.write_text(CSV, encoding="utf-8")
    variants = read_variants(str(path))
    assert len(variants) == 5


def test_parse_tolerates_utf8_bom() -> None:
    variants = parse_variants("\ufeffchrom,pos,ref,alt\nchr1,1,A,G\n")
    assert variants[0].chrom == "chr1"
    assert variants[0].pos == 1
