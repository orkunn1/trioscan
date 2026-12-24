from __future__ import annotations

import math
from pathlib import Path

import pytest

from trioscan import (
    Pedigree,
    TrioVariant,
    analyze_trio,
    calc_mendelian_risk,
    generate_demo,
    main,
    read_pedigree,
    read_trio_vcf,
)


def _var(chrom: str, gene: str, effect: str, af: float, gp: str, gm: str, gf: str, cadd: float = 28.0) -> TrioVariant:
    return TrioVariant(chrom, 1000, ".", "A", "G", gene, effect, "p.X1Y", af, cadd, gp, gm, gf)


def test_denovo_and_ar_hom_and_xlinked() -> None:
    ped = Pedigree("P", "M", "F", proband_sex="M")
    vars_in = [
        _var("2", "SCN1A", "missense", 0.00001, "0/1", "0/0", "0/0"),
        _var("9", "ALDOB", "missense", 0.002, "1/1", "0/1", "0/1"),
        _var("X", "DMD", "nonsense", 0.00005, "1", "0/1", "0"),
    ]
    res = {s.variant.gene: s.mode for s in analyze_trio(vars_in, ped)}
    assert res["SCN1A"] == "De novo"
    assert res["ALDOB"] == "AR-Hom"
    assert res["DMD"] == "X-Linked"


def test_comphet_trans_vs_cis_exclusion() -> None:
    ped = Pedigree("P", "M", "F", proband_sex="F")
    vars_in = [
        # trans faz: biri anneden, biri babadan -> AR-CompHet
        _var("12", "PAH", "missense", 0.002, "0/1", "0/1", "0/0"),
        _var("12", "PAH", "nonsense", 0.0005, "0/1", "0/0", "0/1"),
        # cis faz: ikisi de anneden -> filtrelenmeli
        _var("7", "CFTR", "missense", 0.001, "0/1", "0/1", "0/0"),
        _var("7", "CFTR", "missense", 0.002, "0/1", "0/1", "0/0"),
    ]
    res = analyze_trio(vars_in, ped)
    by_gene: dict[str, set[str]] = {}
    for s in res:
        by_gene.setdefault(s.variant.gene, set()).add(s.mode)
    assert by_gene["PAH"] == {"AR-CompHet"}
    assert by_gene["CFTR"] == {"Filtrelendi"}


def test_autosomal_dominant_inherited() -> None:
    ped = Pedigree("P", "M", "F", proband_sex="F", mother_affected=True, father_affected=False)
    v = _var("15", "FBN1", "missense", 0.0001, "0/1", "0/1", "0/0")
    res = analyze_trio([v], ped)
    assert res[0].mode == "AD"
    assert res[0].score > 0


def test_frequency_and_synonymous_filtering() -> None:
    ped = Pedigree("P", "M", "F")
    vars_in = [
        _var("1", "MTHFR", "missense", 0.30, "1/1", "0/1", "0/1"),
        _var("2", "SCN1A", "synonymous", 0.0001, "0/1", "0/0", "0/0"),
        _var("9", "ALDOB", "missense", 0.001, "./.", "0/1", "0/0"),
    ]
    res = analyze_trio(vars_in, ped)
    assert all(s.mode == "Filtrelendi" and s.score == 0 for s in res)


def test_hardy_weinberg_risk_calculator() -> None:
    r = calc_mendelian_risk("AR", incidence=0.0001)
    assert r["alel_frekansi_q"] == pytest.approx(0.01, abs=1e-5)
    assert r["tasiyici_sikligi_2pq"] == pytest.approx(2 * 0.99 * 0.01, abs=1e-5)
    assert r["bilinen_tasiyici_cift_riski"] == 0.25

    with pytest.raises(ValueError):
        calc_mendelian_risk("INVALID")


def test_demo_vcf_and_cli_pipeline(tmp_path: Path) -> None:
    data_dir = tmp_path / "data"
    out_dir = tmp_path / "out"
    vcf_path, ped_path = generate_demo(data_dir)
    ped = read_pedigree(ped_path)
    variants = read_trio_vcf(vcf_path, ped)
    assert len(variants) == 35

    assert main(["analyze", "--vcf", str(vcf_path), "--pedigree", str(ped_path), "--output-dir", str(out_dir)]) == 0
    for fname in [
        "candidates.csv",
        "all_variants.csv",
        "trio_report.md",
        "inheritance_modes.png",
        "variant_prioritization.png",
    ]:
        p = out_dir / fname
        assert p.exists() and p.stat().st_size > 0

    assert main(["risk", "--mode", "AR", "--incidence", "0.0001"]) == 0
    assert math.isclose(calc_mendelian_risk("AD")["risk"], 0.5)
