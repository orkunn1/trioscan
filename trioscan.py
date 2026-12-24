#!/usr/bin/env python3
"""Klinik trio VCF dosyalarında Mendel kalıtım analizi ve risk hesaplama aracı."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

_DAMAGING = {"missense", "nonsense", "frameshift", "splice", "start_loss", "stop_loss"}
_LOF = {"nonsense", "frameshift", "splice", "start_loss"}

_RECURRENCE_TEXT = {
    "De novo": "~%1-2 (germline mozaisizm riski nedeniyle)",
    "AR-Hom": "%25 hasta, %50 taşıyıcı, %25 sağlam",
    "AR-CompHet": "%25 hasta, %50 taşıyıcı, %25 sağlam",
    "X-Linked": "Erkek çocukta %50 hasta; kız çocukta %50 taşıyıcı",
    "AD": "%50 hasta (etkilenen ebeveynden)",
}


@dataclass
class Pedigree:
    proband: str
    mother: str
    father: str
    proband_sex: str = "M"
    mother_affected: bool = False
    father_affected: bool = False


@dataclass
class TrioVariant:
    chrom: str
    pos: int
    vid: str
    ref: str
    alt: str
    gene: str
    effect: str
    hgvs: str
    af: float
    cadd: float
    gt_proband: str
    gt_mother: str
    gt_father: str


@dataclass
class ScoredVariant:
    variant: TrioVariant
    mode: str
    score: int
    reason: str
    recurrence: str


def _norm_gt(raw: str) -> str:
    """Genotipi 0/0, 0/1, 1/1, 1 veya ./. biçimine indirger."""
    gt = raw.split(":", 1)[0].replace("|", "/").strip()
    if not gt or "." in gt:
        return "./."
    if "/" not in gt:
        return gt  # erkek X kromozomunda hemizigot (0 veya 1)
    parts = sorted(gt.split("/"))
    return f"{parts[0]}/{parts[1]}"


def _has_alt(gt: str) -> bool:
    return gt in {"0/1", "1/1", "1"}


def _is_hom_ref(gt: str) -> bool:
    return gt in {"0/0", "0"}


def _is_hom_alt(gt: str) -> bool:
    return gt in {"1/1", "1"}


def _is_het(gt: str) -> bool:
    return gt == "0/1"


def _is_x(chrom: str) -> bool:
    return chrom.upper().replace("CHR", "") == "X"


def _is_autosome(chrom: str) -> bool:
    c = chrom.upper().replace("CHR", "")
    return c.isdigit() and 1 <= int(c) <= 22


def _parse_info(info_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip().upper()] = v.strip()
    return out


def read_pedigree(path: Path | str) -> Pedigree:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return Pedigree(
        proband=data["proband"],
        mother=data["mother"],
        father=data["father"],
        proband_sex=str(data.get("proband_sex", "M")).upper(),
        mother_affected=bool(data.get("mother_affected", False)),
        father_affected=bool(data.get("father_affected", False)),
    )


def read_trio_vcf(path: Path | str, ped: Pedigree) -> list[TrioVariant]:
    fp = Path(path)
    if not fp.exists():
        raise FileNotFoundError(f"VCF dosyası bulunamadı: {fp}")

    header_cols: list[str] | None = None
    variants: list[TrioVariant] = []
    for raw in fp.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header_cols = line.lstrip("#").split("\t")
            for sample in (ped.proband, ped.mother, ped.father):
                if sample not in header_cols:
                    raise ValueError(f"VCF içinde örnek bulunamadı: {sample}")
            continue
        if header_cols is None:
            continue

        parts = line.split("\t")
        if len(parts) < len(header_cols):
            continue
        col_map = dict(zip(header_cols, parts))
        info = _parse_info(col_map.get("INFO", ""))

        variants.append(
            TrioVariant(
                chrom=col_map["CHROM"],
                pos=int(col_map["POS"]),
                vid=col_map.get("ID", "."),
                ref=col_map["REF"].upper(),
                alt=col_map["ALT"].upper(),
                gene=info.get("GENE", "UNKNOWN"),
                effect=info.get("EFFECT", "unknown").lower(),
                hgvs=info.get("HGVS", ""),
                af=float(info.get("AF", "0")),
                cadd=float(info.get("CADD", "0")),
                gt_proband=_norm_gt(col_map[ped.proband]),
                gt_mother=_norm_gt(col_map[ped.mother]),
                gt_father=_norm_gt(col_map[ped.father]),
            )
        )
    return variants


def _priority_score(v: TrioVariant, mode: str) -> int:
    score = 0
    mode_bonus = {"De novo": 35, "AR-Hom": 35, "AR-CompHet": 33, "X-Linked": 34, "AD": 28}
    score += mode_bonus.get(mode, 0)

    if v.af <= 0.0001:
        score += 25
    elif v.af <= 0.001:
        score += 18
    elif v.af <= 0.01:
        score += 10

    if v.effect in _LOF:
        score += 25
    elif v.effect in _DAMAGING:
        score += 17

    score += min(15, int(round(max(0.0, v.cadd) / 35.0 * 15)))
    return min(100, score)


def analyze_trio(
    variants: list[TrioVariant],
    ped: Pedigree,
    max_af_rec: float = 0.01,
    max_af_dom: float = 0.001,
) -> list[ScoredVariant]:
    # önce tekli kalıtım modellerini değerlendir, comp-het için aday het'leri gen bazlı topla
    single_hits: dict[int, tuple[str, str]] = {}
    comphet_pool: dict[str, list[tuple[int, str]]] = defaultdict(list)

    for idx, v in enumerate(variants):
        gt_p, gt_m, gt_f = v.gt_proband, v.gt_mother, v.gt_father
        if "./." in {gt_p, gt_m, gt_f}:
            single_hits[idx] = ("Filtrelendi", "eksik genotip")
            continue
        if not _has_alt(gt_p):
            single_hits[idx] = ("Filtrelendi", "probandta alt alel yok")
            continue
        if v.effect not in _DAMAGING:
            single_hits[idx] = ("Filtrelendi", f"düşük etki ({v.effect})")
            continue

        if _is_hom_ref(gt_m) and _is_hom_ref(gt_f):
            if v.af <= max_af_dom:
                single_hits[idx] = ("De novo", "her iki ebeveynde yok")
            else:
                single_hits[idx] = ("Filtrelendi", f"de novo için AF yüksek ({v.af:g})")
            continue

        if _is_x(v.chrom) and ped.proband_sex == "M":
            if _has_alt(gt_p) and _is_het(gt_m) and _is_hom_ref(gt_f) and not ped.mother_affected and not ped.father_affected:
                if v.af <= max_af_rec:
                    single_hits[idx] = ("X-Linked", "taşıyıcı anneden erkek probanda")
                else:
                    single_hits[idx] = ("Filtrelendi", f"X-linked için AF yüksek ({v.af:g})")
                continue

        if _is_autosome(v.chrom):
            if _is_hom_alt(gt_p) and _is_het(gt_m) and _is_het(gt_f) and not ped.mother_affected and not ped.father_affected:
                if v.af <= max_af_rec:
                    single_hits[idx] = ("AR-Hom", "iki taşıyıcı ebeveynden homozigot")
                else:
                    single_hits[idx] = ("Filtrelendi", f"AR için AF yüksek ({v.af:g})")
                continue

            if _is_het(gt_p) and ((ped.mother_affected and _has_alt(gt_m)) or (ped.father_affected and _has_alt(gt_f))):
                if v.af <= max_af_dom:
                    single_hits[idx] = ("AD", "etkilenen ebeveynden dominant geçiş")
                else:
                    single_hits[idx] = ("Filtrelendi", f"AD için AF yüksek ({v.af:g})")
                continue

            # trans fazlı comp-het kontrolü için yalnızca tek ebeveynden gelen nadir het'leri sakla
            if _is_het(gt_p) and v.af <= max_af_rec and not ped.mother_affected and not ped.father_affected:
                if _is_het(gt_m) and _is_hom_ref(gt_f):
                    comphet_pool[v.gene].append((idx, "maternal"))
                elif _is_het(gt_f) and _is_hom_ref(gt_m):
                    comphet_pool[v.gene].append((idx, "paternal"))

    for gene, entries in comphet_pool.items():
        origins = {o for _, o in entries}
        if {"maternal", "paternal"}.issubset(origins):
            for idx, origin in entries:
                single_hits[idx] = ("AR-CompHet", f"{gene} trans faz ({origin})")
        else:
            only = next(iter(origins))
            for idx, _ in entries:
                single_hits[idx] = ("Filtrelendi", f"tek ebeveynden ({only}), trans eş yok")

    scored: list[ScoredVariant] = []
    for idx, v in enumerate(variants):
        mode, reason = single_hits.get(idx, ("Filtrelendi", f"AF yüksek veya uyumsuz ({v.af:g})"))
        if mode == "Filtrelendi":
            scored.append(ScoredVariant(v, mode, 0, reason, "-"))
        else:
            scored.append(ScoredVariant(v, mode, _priority_score(v, mode), reason, _RECURRENCE_TEXT[mode]))

    scored.sort(key=lambda s: (-s.score, s.variant.af, s.variant.gene))
    return scored


def calc_mendelian_risk(mode: str, incidence: float | None = None) -> dict[str, Any]:
    m = mode.upper()
    out: dict[str, Any] = {"mode": m}

    if m == "AR":
        out["bilinen_tasiyici_cift_riski"] = 0.25
        out["ozet"] = "İki taşıyıcı ebeveynde her gebelikte %25 hasta, %50 taşıyıcı, %25 sağlam."
        if incidence is not None and 0 < incidence < 1:
            q = math.sqrt(incidence)
            p = 1.0 - q
            carrier = 2.0 * p * q
            out["alel_frekansi_q"] = round(q, 6)
            out["tasiyici_sikligi_2pq"] = round(carrier, 6)
            out["tasiyici_orani_1_de"] = round(1.0 / carrier, 1) if carrier > 0 else None
            out["bir_tasiyici_toplum_esi_riski"] = round(carrier * 0.25, 6)
    elif m == "AD":
        out["risk"] = 0.50
        out["ozet"] = "Bir ebeveyn hasta (heterozigot) ise her gebelikte %50 hasta."
    elif m in {"XLR", "X-LINKED"}:
        out["ozet"] = "Taşıyıcı anneden erkek çocukta %50 hasta, kız çocukta %50 taşıyıcı."
    elif m in {"DE_NOVO", "DENOVO"}:
        out["risk"] = 0.015
        out["ozet"] = "Ebeveyn kanında yoksa tekrar riski düşük (~%1-2, germline mozaisizm)."
    else:
        raise ValueError(f"desteklenmeyen model: {mode} (AR, AD, XLR, DE_NOVO)")

    return out


def generate_demo(output_dir: Path | str) -> tuple[Path, Path]:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    ped = {
        "proband": "PROBAND",
        "mother": "MOTHER",
        "father": "FATHER",
        "proband_sex": "M",
        "mother_affected": False,
        "father_affected": False,
    }
    ped_path = out / "sample_pedigree.json"
    ped_path.write_text(json.dumps(ped, indent=2) + "\n", encoding="utf-8")

    # (chrom, pos, id, ref, alt, gene, effect, hgvs, af, cadd, gt_p, gt_m, gt_f)
    rows = [
        # yüksek öncelikli Mendel adayları
        ("9", 104189856, "rs1800546", "G", "C", "ALDOB", "missense", "p.Ala149Pro", 0.0028, 28.4, "1/1", "0/1", "0/1"),
        ("12", 103234265, "rs5030858", "G", "A", "PAH", "missense", "p.Arg408Trp", 0.0021, 31.2, "0/1", "0/1", "0/0"),
        ("12", 103245910, "rs62516101", "C", "T", "PAH", "nonsense", "p.Arg261*", 0.0004, 34.0, "0/1", "0/0", "0/1"),
        ("2", 166848801, ".", "C", "T", "SCN1A", "missense", "p.Arg1648His", 0.00001, 32.5, "0/1", "0/0", "0/0"),
        ("X", 32361322, ".", "G", "A", "DMD", "nonsense", "p.Gln1142*", 0.00002, 35.0, "1", "0/1", "0"),
        # cis fazlı (yanlış pozitif olabilecek) aynı ebeveynden iki het -> filtrelenmeli
        ("7", 117559590, "rs75527207", "G", "A", "CFTR", "missense", "p.Gly542Arg", 0.0008, 27.0, "0/1", "0/1", "0/0"),
        ("7", 117587799, "rs78655421", "C", "T", "CFTR", "missense", "p.Arg117His", 0.0032, 23.1, "0/1", "0/1", "0/0"),
        # tek başına taşıyıcılık (trans eşi yok)
        ("13", 20763686, "rs80338939", "AC", "A", "GJB2", "frameshift", "p.Gly12Valfs", 0.0075, 29.0, "0/1", "0/0", "0/1"),
        ("11", 5248232, "rs334", "T", "A", "HBB", "missense", "p.Glu7Val", 0.0061, 24.8, "0/1", "0/1", "0/0"),
        ("15", 48779510, "rs14001", "C", "T", "FBN1", "missense", "p.Arg1523Cys", 0.0002, 26.5, "0/1", "0/1", "0/0"),
        # yaygın polimorfizmler, eş anlamlı ve eksik genotipler
        ("1", 11856378, "rs1801133", "G", "A", "MTHFR", "missense", "p.Ala222Val", 0.31, 18.0, "1/1", "0/1", "0/1"),
        ("1", 230845794, "rs699", "A", "G", "AGT", "missense", "p.Met268Thr", 0.42, 11.2, "0/1", "0/1", "0/0"),
        ("2", 166849100, "rs1020", "A", "G", "SCN1A", "synonymous", "p.Thr1600=", 0.0001, 4.1, "0/1", "0/0", "0/0"),
        ("3", 46414943, "rs333", "G", "A", "CCR5", "synonymous", "p.Leu112=", 0.09, 2.3, "0/1", "0/1", "0/0"),
        ("4", 6291001, "rs1120", "T", "C", "WFS1", "intronic", "c.120+8T>C", 0.14, 1.8, "0/1", "0/0", "0/1"),
        ("5", 70247773, "rs1221", "C", "T", "SMN1", "synonymous", "p.Gly287=", 0.004, 5.2, "1/1", "0/1", "0/1"),
        ("6", 26093141, "rs1800562", "G", "A", "HFE", "missense", "p.Cys282Tyr", 0.045, 25.0, "1/1", "0/1", "0/1"),
        ("8", 19813529, "rs268", "A", "G", "LPL", "missense", "p.Asn318Ser", 0.022, 19.4, "0/1", "0/1", "0/0"),
        ("10", 89692905, "rs2040", "C", "T", "PTEN", "intronic", "c.210-12C>T", 0.001, 3.0, "0/1", "0/0", "0/0"),
        ("11", 108175462, "rs1801516", "G", "A", "ATM", "missense", "p.Asp1853Asn", 0.15, 16.5, "0/1", "0/0", "0/1"),
        ("12", 111884608, "rs671", "G", "A", "ALDH2", "missense", "p.Glu504Lys", 0.08, 22.0, "0/1", "0/1", "0/0"),
        ("13", 32914438, "rs144848", "A", "C", "BRCA2", "missense", "p.Asn372His", 0.27, 13.7, "1/1", "0/1", "0/1"),
        ("14", 94844947, "rs28929474", "C", "T", "SERPINA1", "missense", "p.Glu366Lys", 0.018, 26.8, "0/1", "0/0", "0/1"),
        ("16", 3293407, "rs28940579", "T", "C", "MEFV", "missense", "p.Met694Val", 0.015, 22.1, "0/1", "0/1", "0/0"),
        ("17", 41245466, "rs799917", "G", "A", "BRCA1", "missense", "p.Pro871Leu", 0.34, 14.0, "0/1", "0/0", "0/1"),
        ("17", 7579472, "rs1042522", "G", "C", "TP53", "missense", "p.Pro72Arg", 0.62, 10.5, "0/1", "0/1", "0/0"),
        ("19", 11216264, "rs688", "C", "T", "LDLR", "synonymous", "p.Asn591=", 0.41, 6.2, "1/1", "0/1", "0/1"),
        ("19", 45411941, "rs429358", "T", "C", "APOE", "missense", "p.Cys130Arg", 0.15, 21.3, "0/1", "0/1", "0/0"),
        ("20", 44640112, "rs1800961", "C", "T", "HNF4A", "missense", "p.Thr139Ile", 0.031, 20.1, "0/1", "0/0", "0/1"),
        ("21", 34923410, "rs22281", "A", "G", "SON", "synonymous", "p.Ala44=", 0.12, 1.9, "0/1", "0/1", "0/0"),
        ("22", 19951271, "rs4680", "G", "A", "COMT", "missense", "p.Val158Met", 0.48, 17.6, "1/1", "0/1", "0/1"),
        ("1", 55516888, "rs11591147", "G", "T", "PCSK9", "missense", "p.Arg46Leu", 0.016, 20.8, "0/1", "0/0", "0/1"),
        ("9", 104190112, ".", "T", "C", "ALDOB", "missense", "p.Tyr173His", 0.0005, 24.0, "./.", "0/1", "0/0"),
        ("2", 166849999, ".", "G", "A", "SCN1A", "missense", "p.Glu1700Lys", 0.0002, 23.4, "0/0", "0/1", "0/0"),
        ("X", 153296777, "rs2020", "A", "G", "MECP2", "synonymous", "p.Pro120=", 0.002, 3.5, "1", "0/1", "0"),
    ]

    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##source=trioscan_demo",
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene symbol">',
        '##INFO=<ID=EFFECT,Number=1,Type=String,Description="Predicted effect">',
        '##INFO=<ID=HGVS,Number=1,Type=String,Description="Protein change">',
        '##INFO=<ID=AF,Number=1,Type=Float,Description="Population allele frequency">',
        '##INFO=<ID=CADD,Number=1,Type=Float,Description="CADD Phred score">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tMOTHER\tFATHER",
    ]
    for ch, pos, vid, ref, alt, gene, eff, hgvs, af, cadd, gp, gm, gf in rows:
        info = f"GENE={gene};EFFECT={eff};HGVS={hgvs};AF={af};CADD={cadd}"
        vcf_lines.append(f"{ch}\t{pos}\t{vid}\t{ref}\t{alt}\t99\tPASS\t{info}\tGT\t{gp}\t{gm}\t{gf}")

    vcf_path = out / "sample_trio.vcf"
    vcf_path.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")
    return vcf_path, ped_path


def write_outputs(scored: list[ScoredVariant], out_dir: Path, ped: Pedigree) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    header = [
        "chrom", "pos", "id", "gene", "ref", "alt", "effect", "hgvs",
        "af", "cadd", "gt_proband", "gt_mother", "gt_father",
        "inheritance_mode", "priority_score", "recurrence_risk", "reason",
    ]

    def _row(s: ScoredVariant) -> list[Any]:
        v = s.variant
        return [
            v.chrom, v.pos, v.vid, v.gene, v.ref, v.alt, v.effect, v.hgvs,
            v.af, v.cadd, v.gt_proband, v.gt_mother, v.gt_father,
            s.mode, s.score, s.recurrence, s.reason,
        ]

    candidates = [s for s in scored if s.mode != "Filtrelendi"]
    with (out_dir / "candidates.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(_row(s) for s in candidates)

    with (out_dir / "all_variants.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(_row(s) for s in scored)

    counts = Counter(s.mode for s in scored)
    lines = [
        "# trioscan Analiz Raporu",
        "",
        f"- Proband: `{ped.proband}` (cinsiyet: `{ped.proband_sex}`), Anne: `{ped.mother}`, Baba: `{ped.father}`",
        f"- Toplam varyant: `{len(scored)}` -> Mendel adayı: **`{len(candidates)}`** (elenen: `{counts.get('Filtrelendi', 0)}`)",
        "",
        "## Öncelikli aday varyantlar",
        "",
        "| Gen | Değişim | Etki | AF | CADD | Model | Skor | Tekrar Riski | Not |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for s in candidates:
        v = s.variant
        lines.append(
            f"| {v.gene} | `{v.hgvs or f'{v.ref}>{v.alt}'}` | {v.effect} | {v.af:g} | {v.cadd:.1f} | "
            f"**{s.mode}** | {s.score} | {s.recurrence} | {s.reason} |"
        )

    lines.extend([
        "",
        "![Kalıtım Modelleri](inheritance_modes.png)",
        "![Varyant Önceliklendirme](variant_prioritization.png)",
        "",
        "> Bu araç yalnızca araştırma ve eğitim amaçlıdır; klinik karar için sertifikalı genetik değerlendirme gerekir.",
        "",
    ])
    (out_dir / "trio_report.md").write_text("\n".join(lines), encoding="utf-8")


def plot_inheritance_modes(scored: list[ScoredVariant], path: Path) -> Path:
    counts = Counter(s.mode for s in scored)
    order = ["De novo", "AR-Hom", "AR-CompHet", "X-Linked", "AD", "Filtrelendi"]
    labels = [m for m in order if counts.get(m, 0) > 0]
    vals = [counts[m] for m in labels]
    palette = {
        "De novo": "#D62828",
        "AR-Hom": "#2A9D8F",
        "AR-CompHet": "#457B9D",
        "X-Linked": "#8338EC",
        "AD": "#E76F51",
        "Filtrelendi": "#ADB5BD",
    }

    fig, ax = plt.subplots(figsize=(7.8, 4.3))
    bars = ax.barh(labels[::-1], vals[::-1], color=[palette.get(lb, "#6C757D") for lb in labels[::-1]], edgecolor="white", height=0.6)
    for b in bars:
        w = b.get_width()
        ax.text(w + 0.35, b.get_y() + b.get_height() / 2, str(int(w)), va="center", fontsize=9)
    ax.set_xlabel("Varyant sayısı")
    ax.set_xlim(0, max(vals, default=5) + 3.5)
    ax.set_title("Trio VCF Kalıtım Modeli ve Filtreleme Özeti", fontsize=12, fontweight="bold", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_prioritization(scored: list[ScoredVariant], path: Path) -> Path:
    palette = {
        "De novo": "#D62828",
        "AR-Hom": "#2A9D8F",
        "AR-CompHet": "#457B9D",
        "X-Linked": "#8338EC",
        "AD": "#E76F51",
        "Filtrelendi": "#ADB5BD",
    }
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    seen: set[str] = set()
    for s in scored:
        v = s.variant
        x = -math.log10(max(v.af, 1e-6))
        y = v.cadd
        label = s.mode if s.mode not in seen else None
        seen.add(s.mode)
        ax.scatter(
            x, y, c=palette.get(s.mode, "#6C757D"),
            s=125 if s.mode != "Filtrelendi" else 36,
            alpha=0.92 if s.mode != "Filtrelendi" else 0.55,
            edgecolors="white" if s.mode != "Filtrelendi" else "none",
            linewidths=0.7, label=label, zorder=3 if s.mode != "Filtrelendi" else 2,
        )
        if s.mode != "Filtrelendi":
            ax.annotate(
                f"{v.gene} ({s.mode})", xy=(x, y), xytext=(6, 4),
                textcoords="offset points", fontsize=8, fontweight="bold", color="#222222",
            )

    ax.axvline(-math.log10(0.01), color="#666666", ls="--", lw=0.9, alpha=0.7)
    ax.set_xlabel("Nadirlik (-log10 Alel Frekansı)")
    ax.set_ylabel("CADD Skoru")
    ax.set_title("Varyant Önceliklendirme: Nadirlik vs. Zararlılık", fontsize=12, fontweight="bold", pad=10)
    ax.legend(frameon=True, facecolor="white", loc="lower right", fontsize=8.5)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def _run_analysis(vcf_path: Path, ped_path: Path, out_dir: Path, max_af_rec: float, max_af_dom: float) -> int:
    ped = read_pedigree(ped_path)
    variants = read_trio_vcf(vcf_path, ped)
    scored = analyze_trio(variants, ped, max_af_rec=max_af_rec, max_af_dom=max_af_dom)
    write_outputs(scored, out_dir, ped)
    plot_inheritance_modes(scored, out_dir / "inheritance_modes.png")
    plot_prioritization(scored, out_dir / "variant_prioritization.png")

    cand_counts = Counter(s.mode for s in scored if s.mode != "Filtrelendi")
    print(f"bitti -> {out_dir}/ ({len(variants)} varyant, {sum(cand_counts.values())} aday) | {dict(cand_counts)}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="trioscan", description="Klinik trio VCF Mendel kalıtım analiz aracı")
    sub = p.add_subparsers(dest="command")

    d = sub.add_parser("demo", help="Örnek trio VCF ve pedigree JSON üret")
    d.add_argument("--output-dir", default=".")

    a = sub.add_parser("analyze", help="Trio VCF analizini çalıştır")
    a.add_argument("--vcf", required=True)
    a.add_argument("--pedigree", required=True)
    a.add_argument("--output-dir", default="results")
    a.add_argument("--max-af-rec", type=float, default=0.01)
    a.add_argument("--max-af-dom", type=float, default=0.001)

    r = sub.add_parser("risk", help="Hardy-Weinberg taşıyıcı sıklığı ve tekrar riski hesapla")
    r.add_argument("--mode", required=True, choices=["AR", "AD", "XLR", "DE_NOVO"])
    r.add_argument("--incidence", type=float, default=None, help="AR hastalık insidansı (örn. 0.0001)")
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command is None:
        out = Path("results")
        vp, pp = generate_demo(out / "demo_data")
        return _run_analysis(vp, pp, out, 0.01, 0.001)

    if args.command == "demo":
        vp, pp = generate_demo(args.output_dir)
        print(f"demo veri yazıldı -> {vp}, {pp}")
        return 0

    if args.command == "analyze":
        return _run_analysis(Path(args.vcf), Path(args.pedigree), Path(args.output_dir), args.max_af_rec, args.max_af_dom)

    if args.command == "risk":
        res = calc_mendelian_risk(args.mode, incidence=args.incidence)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
