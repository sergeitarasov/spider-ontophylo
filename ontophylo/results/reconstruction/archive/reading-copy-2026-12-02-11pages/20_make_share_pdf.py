#!/usr/bin/env python3
"""Portable reading copy from completed scientific outputs; no inference.

Run with the bundled Python (ReportLab + pypdf), from any working directory.
Final mode requires both complete refinement manifests and validated figures.
--draft writes only the first seven pages to /tmp for layout review.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
from xml.sax.saxutils import escape

from PIL import Image
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle
from pypdf import PdfReader


PROJECT = Path(__file__).resolve().parents[2]
ROOT = PROJECT / "results/reconstruction"
DATASETS = ("savimatrix", "silva_moreira")
LABELS = {"savimatrix": "Savimatrix", "silva_moreira": "Silva-Moreira"}
GROUPS = {"male_palp": "Male palp", "female_genitalia": "Female genitalia",
          "prosoma": "Prosoma", "female_palp": "Female palp", "legs": "Legs",
          "abdomen": "Abdomen", "behaviour": "Behaviour", "whole_phenome": "Whole phenome"}
INK = colors.HexColor("#20313d")
BLUE = colors.HexColor("#1c5d85")
PALE = colors.HexColor("#edf3f7")
GREY = colors.HexColor("#56636b")
SOURCES: dict[Path, str] = {}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def source(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Required completed output is missing: {path}")
    SOURCES[path] = sha(path)
    return path


def rows(path: Path) -> list[dict[str, str]]:
    with source(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def truth(value: str) -> bool:
    assert value in ("TRUE", "FALSE"), value
    return value == "TRUE"


def number(value: str | float, digits: int = 4) -> str:
    value = float(value)
    assert math.isfinite(value)
    return f"{value:.{digits}g}"


def unique(table: list[dict], column: str) -> str:
    values = {row[column] for row in table}
    assert len(values) == 1, (column, values)
    return values.pop()


def load_dataset(dataset: str, final: bool) -> dict:
    directory = ROOT / dataset
    data = {"dataset": dataset, "directory": directory, "label": LABELS[dataset]}
    for key, filename in {
        "chars": "character-manifest.csv", "fits": "fit-summary.csv",
        "q": "q-rate-qc.csv", "maps": "map-rate-qc.csv",
        "retained": "retained-characters.csv", "groups": "group-character-counts.csv",
        "corr": "summary/branch_correlations.csv", "temporal": "summary/temporal_correlations.csv",
        "cutoffs": "figures/acceleration-cutoff-summary.csv",
        "frequency": "figures/accelerated-branch-frequencies.csv",
        "whole_cutoff": "figures/whole-phenome-cutoff-summary.csv",
        "character_diagnostics": "character-diagnostics/all-characters.csv",
    }.items():
        data[key] = rows(directory / filename)
    summary = source(directory / "summary/reconstruction-summary.rds")
    rates = source(directory / "group_branch_rates.rds")
    for row in data["frequency"] + data["cutoffs"] + data["whole_cutoff"]:
        assert row["summary_sha256"] == SOURCES[summary]
        assert row["rates_sha256"] == SOURCES[rates]
    assert sum(int(x["retained_characters"]) for x in data["groups"]) == len(data["retained"])
    assert all(not truth(x["empty_group"]) for x in data["groups"])
    assert len(data["maps"]) == len(data["q"]) - sum(truth(x["q_outlier"]) for x in data["q"])
    assert len(data["retained"]) == len(data["maps"]) - sum(truth(x["rate_outlier"]) for x in data["maps"])
    assert all(int(x["n_maps"]) == 1000 for x in data["maps"])
    nbranches = int(unique(data["cutoffs"], "n_branches"))
    data["taxa"] = (nbranches + 2) // 2
    data["boundary"] = sum(truth(x["retained_for_primary"]) and x["selected_model_boundary"] == "TRUE"
                           for x in data["character_diagnostics"])
    if final:
        manifest_path = directory / "pnhpp_refinement/full-manifest.csv"
        data["refined"] = rows(manifest_path)
        data["join_comparison"] = rows(directory / "pnhpp_refinement/join-comparison.csv")
        data["plot_metadata"] = rows(directory / "figures/pnhpp-refined-plot-metadata.csv")
        expected = {x["group"] for x in data["groups"]} | {"whole_phenome"}
        assert {x["group"] for x in data["refined"]} == expected
        assert len(data["refined"]) == len(expected)
        assert {x["group"] for x in data["plot_metadata"]} == expected
        for record in data["refined"]:
            assert int(record["resolution"]) == 4000 and int(record["maps"]) == 100
            assert truth(record["add_psd"]) and truth(record["selected_history_identity"])
            assert truth(record["expected_settings_match"])
            if truth(record["loess_valid"]):
                assert int(record["loess_negative_bins"]) == 0 and int(record["loess_nonfinite_bins"]) == 0
            assert abs(float(record["integrated_rate"]) - float(record["gamma_mean"])) < 1e-8 * max(1, float(record["gamma_mean"]))
            plot = next(x for x in data["plot_metadata"] if x["group"] == record["group"])
            assert plot["manifest_sha256"] == SOURCES[manifest_path]
            assert plot["summary_sha256"] == SOURCES[summary]
            assert plot["result_sha256"] == record["sha256"]
            assert plot["intensity_field"] == record["intensity_field"]
            assert truth(plot["expected_settings_match"]) and not truth(plot["partial"])
            for comparison in data["join_comparison"]:
                if comparison["group"] == record["group"]:
                    assert comparison["refined_result_sha256"] == record["sha256"]
        source(directory / "figures/pnhpp-refined-whole-phenome.png")
    return data


def fonts() -> None:
    directory = Path("/System/Library/Fonts/Supplemental")
    for name, file in (("Arial", "Arial.ttf"), ("Arial-Bold", "Arial Bold.ttf"), ("Arial-Italic", "Arial Italic.ttf")):
        pdfmetrics.registerFont(TTFont(name, str(directory / file)))
    pdfmetrics.registerFontFamily("Arial", normal="Arial", bold="Arial-Bold", italic="Arial-Italic", boldItalic="Arial-Bold")


class Report:
    def __init__(self, path: Path, draft: bool):
        self.canvas = canvas.Canvas(str(path), pagesize=A4, pageCompression=1)
        self.canvas.setTitle("Spider OntoPhylo: reconstruction and diagnostic reading copy")
        self.canvas.setAuthor("Spider OntoPhylo project")
        self.draft = draft
        self.page = 0
        self.style = ParagraphStyle("body", fontName="Arial", fontSize=10.4, leading=14.1,
                                    textColor=INK, spaceAfter=8, alignment=TA_LEFT)
        self.small = ParagraphStyle("small", parent=self.style, fontSize=9, leading=11.8)
        self.heading = ParagraphStyle("heading", parent=self.style, fontName="Arial-Bold", fontSize=13, leading=17)

    def start(self, title: str, kicker: str, size=A4) -> None:
        if self.page:
            self.end()
        self.page += 1
        self.width, self.height = size
        self.canvas.setPageSize(size)
        self.canvas.bookmarkPage(f"page-{self.page}")
        self.canvas.addOutlineEntry(title, f"page-{self.page}", level=0)
        self.left = 17 * mm
        self.right = self.width - self.left
        self.textwidth = self.right - self.left
        self.canvas.setFillColor(BLUE)
        self.canvas.setFont("Arial-Bold", 9)
        self.canvas.drawString(self.left, self.height - 17 * mm, kicker.upper())
        self.canvas.setFillColor(INK)
        self.canvas.setFont("Arial-Bold", 21)
        self.canvas.drawString(self.left, self.height - 29 * mm, title)
        self.y = self.height - 36 * mm

    def paragraph(self, text: str, small=False, width=None, x=None) -> None:
        width = self.textwidth if width is None else width
        x = self.left if x is None else x
        p = Paragraph(text, self.small if small else self.style)
        _, height = p.wrap(width, self.height)
        assert self.y - height > 19 * mm, (self.page, text[:70], self.y - height)
        p.drawOn(self.canvas, x, self.y - height)
        self.y -= height + (7 if small else 9)

    def subhead(self, text: str) -> None:
        self.y -= 4
        p = Paragraph(text, self.heading)
        _, height = p.wrap(self.textwidth, 100)
        p.drawOn(self.canvas, self.left, self.y - height)
        self.y -= height + 6

    def table(self, headers: list[str], values: list[list], widths=None, font=9.0) -> None:
        style = ParagraphStyle("cell", parent=self.small, fontSize=font, leading=font + 2.4)
        header_style = ParagraphStyle("headercell", parent=style, fontName="Arial-Bold")
        table = [[Paragraph(escape(str(x)), header_style) for x in headers]]
        table += [[Paragraph(escape(str(x)), style) for x in row] for row in values]
        t = Table(table, colWidths=widths, repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), PALE),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 5), ("RIGHTPADDING", (0, 0), (-1, -1), 5),
            ("TOPPADDING", (0, 0), (-1, -1), 5), ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ("LINEBELOW", (0, 0), (-1, 0), 0.6, colors.HexColor("#aebfca")),
            ("LINEBELOW", (0, 1), (-1, -1), 0.3, colors.HexColor("#d9e1e6")),
        ]))
        w, h = t.wrap(self.textwidth, self.height)
        assert w <= self.textwidth + 1 and self.y - h > 19 * mm, (self.page, w, h, self.y)
        t.drawOn(self.canvas, self.left, self.y - h)
        self.y -= h + 11

    def image(self, path: Path, width: float, x=None) -> None:
        source(path)
        with Image.open(path) as im:
            iw, ih = im.size
        height = width * ih / iw
        x = (self.width - width) / 2 if x is None else x
        assert self.y - height > 19 * mm, (self.page, height, self.y)
        self.canvas.drawImage(str(path), x, self.y - height, width, height, mask="auto")
        self.y -= height + 6

    def end(self) -> None:
        self.canvas.setStrokeColor(colors.HexColor("#d4dfe5"))
        self.canvas.line(self.left, 16 * mm, self.right, 16 * mm)
        self.canvas.setFont("Arial", 8.5)
        self.canvas.setFillColor(GREY)
        footer = "DRAFT layout review" if self.draft else "Spider OntoPhylo | 2 December 2026 | See index.html for full results"
        self.canvas.drawString(self.left, 11 * mm, footer)
        self.canvas.drawRightString(self.right, 11 * mm, str(self.page))
        self.canvas.showPage()

    def finish(self) -> None:
        self.end()
        self.canvas.save()


def overview(report: Report, data: list[dict], validation: list[dict]) -> None:
    report.start("Spider character evolution", "Reading copy | Results and diagnostics")
    report.paragraph("Independent-character reconstructions for two supplied matrices and their dated trees. "
                     "The primary analysis follows the Hymenoptera workflow; the continuous-rate refinement is documented separately.")
    report.table(["Input / analysis stage", "Savimatrix", "Silva-Moreira"], [
        ["Taxa", *[x["taxa"] for x in data]], ["Supplied characters", *[len(x["chars"]) for x in data]],
        ["Variable characters fitted", *[len(x["fits"]) for x in data]],
        ["Excluded before mapping: fitted-Q filter", *[sum(truth(r["q_outlier"]) for r in x["q"]) for x in data]],
        ["Characters mapped (1,000 maps each)", *[len(x["maps"]) for x in data]],
        ["Excluded after mapping: mapped-rate filter", *[sum(truth(r["rate_outlier"]) for r in x["maps"]) for x in data]],
        ["Retained characters / phenomic groups", *[f'{len(x["retained"])} / {len(x["groups"])}' for x in data]],
    ], [report.textwidth * 0.57, report.textwidth * 0.215, report.textwidth * 0.215])
    report.paragraph("Every variable character was fitted with ER, SYM and ARD models, FitzJohn root treatment, AICc selection, "
                     "and the paper's <b>nstarts = 0</b> setting. Mathematically undefined AICc candidates were recorded. "
                     "Inapplicable scores were treated as unknown; character dependencies were omitted. Raw inputs were preserved.")
    report.subhead("Two distinct rate filters")
    report.paragraph("<b>Fitted Q:</b> the unweighted mean of state exit rates, -mean(diag(Q)); exclude values greater than "
                     "1,000 times the matrix-specific median. <b>Mapped rate:</b> mean total character changes across maps "
                     "divided by summed branch durations; exclude values greater than Q3 + 10 IQR.", small=True)
    report.table(["Dataset", "Fitted-Q cutoff", "Mapped-rate cutoff"], [
        [x["label"], unique(x["q"], "q_threshold"), unique(x["maps"], "rate_threshold")] for x in data
    ], [report.textwidth * 0.28, report.textwidth * 0.36, report.textwidth * 0.36], font=9)
    report.paragraph("Both use inverse source time units, but measure different quantities. Values equal to a cutoff are retained. "
                     "Boundary estimates and optimization warnings are separate diagnostics, not automatic exclusion rules.", small=True)
    maximum = max(abs(float(x["mean_Q_exit_rate_relative_change"])) for x in validation) * 100
    report.paragraph(f"Retained selected-model boundary flags: <b>{data[0]['boundary']} and {data[1]['boundary']}</b>. "
                     f"A fixed five-restart validation of {len(validation)} flagged characters changed "
                     f"{sum(truth(x['selected_model_changed']) for x in validation)} selected models; the largest selected-Q change was "
                     f"{maximum:.4f}%. {sum(int(x['residual_nesting_violations']) for x in validation)} nested-likelihood violations remained. "
                     "The primary fits and maps were not replaced.", small=True)


def character_page(report: Report, data: dict) -> None:
    report.start(f"{data['label']}: character rates", "Fitted-Q and mapped-rate diagnostics")
    report.paragraph("Distributions across characters. The two rate measures are different estimands; the marked cutoffs are "
                     "the preset rate filters, not thresholds for optimization reliability.")
    # Native figure width is 210 mm; its own white plot margins protect the labels.
    report.image(data["directory"] / "figures/character-rate-distributions.png", 210 * mm)
    report.paragraph("<b>Mapped uncertainty:</b> each mapped character has 1,000 saved total-change and whole-tree-rate values. "
                     "The character table gives their mean, median, 2.5th and 97.5th percentiles, SD and CV. "
                     "These are conditional mapping ranges, not uncertainty intervals for the fitted Q matrix.", small=True)
    report.paragraph("Unmapped characters have <b>NA</b> mapping statistics, never artificial zero histories. "
                     "A zero mapping outcome remains a real zero; CV is undefined when the mean is zero. "
                     "The searchable character report includes all supplied characters and every exclusion and diagnostic flag.", small=True)


def correlation_page(report: Report, data: list[dict]) -> None:
    report.start("Regional associations", "Significant pairs and group composition")
    report.paragraph("Only pairs with Bonferroni-adjusted P &lt; 0.05 are listed. Correlations use mean branch rates, "
                     "log(rate + 10<super>-6</super>), column z-scores and 1st-99th-percentile filtering. "
                     "The number of included branches therefore differs among pairs.")
    values = []
    for x in data:
        for row in x["corr"]:
            if row["p_bonferroni"] not in ("NA", "") and float(row["p_bonferroni"]) < .05:
                values.append([x["label"], f'{GROUPS[row["group1"]]} / {GROUPS[row["group2"]]}', row["n"],
                               number(row["r"], 3), number(row["p_bonferroni"], 3)])
    report.table(["Dataset", "Region pair", "n", "r", "Adjusted P"], values,
                 [91, 178, 30, 43, report.textwidth - 342])
    report.paragraph("<b>Nominal inference:</b> these tests do not model phylogenetic dependence among branches. "
                     "A correlation does not establish a developmental connection or causal interaction. "
                     "Full nonsignificant coefficients are retained in the HTML tables; they are not set to zero.")
    report.subhead("Retained character counts")
    region_values = []
    for group in GROUPS:
        if group == "whole_phenome":
            continue
        counts = []
        for x in data:
            match = next((r for r in x["groups"] if r["group"] == group), None)
            counts.append(match["retained_characters"] if match else "Not supplied")
        region_values.append([GROUPS[group], *counts])
    report.table(["Phenomic group", "Savimatrix", "Silva-Moreira"], region_values,
                 [report.textwidth * .5, report.textwidth * .25, report.textwidth * .25])
    report.paragraph("Silva-Moreira's behaviour partition is a functional group. Whole-phenome branch rates sum all retained "
                     "individual-character changes per branch duration; they are not divided by character count. "
                     "The matrices differ in sampling and character content, so absolute rates are not controlled between-matrix comparisons.", small=True)


def neff_page(report: Report, data: list[dict]) -> None:
    report.start("What the acceleration cutoff means", "Neff+ and phenomic coordination (Pc)")
    report.paragraph("<b>For each group in each stochastic map</b>, calculate the 95th percentile (q95) of its branch rates "
                     "using R's type-7 quantile. A nonconstant vector marks branches with rate <b>&gt;= q95</b> as accelerated. "
                     "Constant vectors are unclassified. The threshold is never applied to mean rates or to Neff+ itself.")
    report.paragraph("At each time slice, each active lineage has a binary pattern across the elementary groups. "
                     "<b>Neff+ = f+ x exp(H+)</b>, where f+ is the fraction of lineages with at least one accelerated group and "
                     "H+ is the Shannon entropy of the nonzero patterns. <b>Pc</b> is the mean fraction of accelerated groups "
                     "across all active lineages. The whole phenome is a comparison trajectory, <b>not an extra pattern bit</b>.")
    report.subhead("The zero-cutoff limitation matters")
    sav = next(x for x in data[0]["cutoffs"] if x["group"] == "abdomen")
    zero = int(sav["nonconstant_zero_cutoff_maps"])
    report.paragraph(f"Savimatrix has <b>{zero}/1,000</b> nonconstant abdomen maps with q95 = 0. "
                     "The inclusive rule then marks zero-rate branches as accelerated: all 78 branches in those maps. "
                     "The strict sensitivity uses rate &gt; q95. Its mean accelerated-branch count is "
                     f"{float(sav['strict_accelerated_mean']):.3f}, versus {float(sav['primary_accelerated_mean']):.3f} under the primary rule.")
    report.paragraph("The flagged Savimatrix grouping sensitivity moves CH223 to abdomen and CH225 to legs; CH224 was already "
                     "excluded for one observed state. Zero-cutoff abdomen cases fall to two, with whole-phenome rates unchanged. "
                     "Phenomic metric magnitudes are consequently sensitive to the small abdomen group. Silva-Moreira has no zero-q95 cases.")
    report.subhead("Comparison with whole-phenome mean trajectories")
    temporal = []
    for x in data:
        for row in x["temporal"]:
            if row["variant"] == "primary":
                temporal.append([x["label"], "Neff+" if row["metric"] == "Neff_plus" else "Pc",
                                 "Ordinary" if row["method"] == "ordinary" else "Detrended",
                                 row["n"], number(row["r"], 3), number(row["p_bonferroni"], 3)])
    report.table(["Dataset", "Metric", "Method", "Bins", "r", "Adjusted P"], temporal,
                 [91, 45, 80, 35, 44, report.textwidth - 295])
    report.paragraph("No comparison reaches the adjusted threshold. Tests use only four or five complete 20-unit bins. "
                     "Detrended tests use n - 3 degrees of freedom; neither detrending nor map intervals correct temporal autocorrelation. "
                     "Trajectory plots and strict/group sensitivities are available through index.html.", small=True)


def tree_panel(report: Report, records: list[dict], x: float, top: float, width: float, height: float, group: str) -> None:
    c = report.canvas
    edges = [(int(r["parent"]), int(r["child"]), float(r["branch_length"]), float(r["primary_frequency"])) for r in records]
    assert len(edges) == len({child for _, child, _, _ in edges})
    assert all(length > 0 and 0 <= f <= 1 for _, _, length, f in edges)
    children: dict[int, list[int]] = {}
    for parent, child, _, _ in edges:
        children.setdefault(parent, []).append(child)
    roots = set(children) - {child for _, child, _, _ in edges}
    assert len(roots) == 1
    root = next(iter(roots))
    times = {root: 0.0}
    tip_order = []
    edge_lookup = {(p, ch): length for p, ch, length, _ in edges}

    def visit(node):
        if node not in children:
            tip_order.append(node)
        for child in children.get(node, []):
            times[child] = times[node] + edge_lookup[node, child]
            visit(child)
    visit(root)
    depth = max(times.values())
    # Keep supplied durations; Silva retains its accepted 1e-6 rounding spread.
    assert max(times[t] for t in tip_order) - min(times[t] for t in tip_order) < 1e-8 * max(1, depth)
    ys = {tip: i for i, tip in enumerate(reversed(tip_order))}

    def locate(node):
        if node not in ys:
            ys[node] = sum(locate(ch) for ch in children[node]) / len(children[node])
        return ys[node]
    locate(root)
    c.setFillColor(INK)
    c.setFont("Arial-Bold", 10)
    c.drawString(x, top, GROUPS[group])
    c.setFont("Arial", 9)
    c.setFillColor(GREY)
    c.drawString(x, top - 12, f"q95 of map 10: {number(records[0]['map_10_cutoff'], 4)}")
    chart_top, chart_bottom = top - 23, top - height + 29
    left, right = x + 3, x + width - 7
    X = lambda node: left + (right - left) * times[node] / depth
    Y = lambda node: chart_bottom + (chart_top - chart_bottom) * ys[node] / (len(tip_order) - 1)
    c.setLineCap(1)
    c.setLineWidth(.48)
    c.setStrokeColor(colors.HexColor("#bec7cc"))
    for node, chs in children.items():
        c.line(X(node), min(Y(ch) for ch in chs), X(node), max(Y(ch) for ch in chs))
    for parent, child, _, value in edges:
        c.setStrokeColor(colors.Color((.87 * (1 - value) + .07 * value),
                                      (.89 * (1 - value) + .29 * value),
                                      (.90 * (1 - value) + .48 * value)))
        c.setLineWidth(.9)
        c.line(X(parent), Y(child), X(child), Y(child))
    c.setFont("Arial", 9)
    c.setFillColor(GREY)
    c.drawString(left, chart_bottom - 13, f"{depth:.1f}")
    c.drawRightString(right, chart_bottom - 13, "0")


def acceleration_page(report: Report, data: dict) -> None:
    report.start(f"{data['label']}: accelerated branches", "Primary inclusive q95 rule | 1,000 conditional maps")
    report.paragraph("Colour is the fraction of maps in which that branch meets its group's map-specific rule. "
                     "This is conditional classification stability, not a significance probability. "
                     "Labels give the preselected map-10 cutoff in individual-character changes per source time unit.", small=True)
    groups = [x["group"] for x in data["groups"]]
    nrows = math.ceil(len(groups) / 2)
    available = report.y - 57 * mm
    panel_height = available / nrows
    panel_width = (report.textwidth - 9 * mm) / 2
    top = report.y - 4
    for i, group in enumerate(groups):
        records = [r for r in data["frequency"] if r["group"] == group]
        tree_panel(report, records, report.left + (i % 2) * (panel_width + 9 * mm),
                   top - (i // 2) * panel_height, panel_width, panel_height, group)
    report.y = top - nrows * panel_height - 8
    c = report.canvas
    for i in range(100):
        value = i / 99
        c.setFillColor(colors.Color(.87 * (1 - value) + .07 * value,
                                    .89 * (1 - value) + .29 * value, .90 * (1 - value) + .48 * value))
        c.rect(report.left + i * 1.1, report.y, 1.2, 7, fill=1, stroke=0)
    c.setFillColor(INK)
    c.setFont("Arial", 9)
    c.drawString(report.left, report.y - 11, "0")
    c.drawRightString(report.left + 110, report.y - 11, "1")
    c.drawString(report.left + 128, report.y, "Acceleration frequency; age runs from root to present")
    c.drawString(report.left + 128, report.y - 11, "Ages in source time units")
    report.y -= 25
    report.paragraph("Taxon labels, binary map-10 trees, strict-cutoff trees and the separate whole-phenome reference "
                     "are in the linked full PDFs. Whole-phenome acceleration never enters Neff+/Pc pattern dimensions.", small=True)


def refinement_page(report: Report, data: list[dict]) -> None:
    report.start("Continuous rates: refined pNHPP", "Same selected histories | Improved grid and boundary treatment")
    report.paragraph("Each phenomic unit uses the <b>same 100 fixed histories per retained character</b> (map 10, 20, ..., 1000). "
                     "Resolution 4,000 and reflected pseudodata were selected after a fixed 2 x 2 pilot on the two previously failing units. "
                     "This refinement leaves the original 1,000-map branch rates, correlations, Neff+ and Pc unchanged.")
    report.paragraph("The earlier one-sided Markov kernel forced the exact root density to zero without reflection. "
                     "Reflected event times supply boundary support and affect bandwidth selection. They are <b>not counted as evolutionary events</b>. "
                     "The Gamma scaling uses shape = 0.01 + sum(composite counts), rate = 100.01.", small=True)
    report.paragraph("Finer discretization can preserve more composite transitions, so its integrated intensity can change. "
                     "The table reports mean composite events per selected history, their fraction of original individual-character events, "
                     "and the integrated intensity. Composite-event rates differ from the primary sums of individual-character changes.", small=True)
    values = []
    for x in data:
        for row in x["refined"]:
            values.append(["Savi" if x["dataset"] == "savimatrix" else "Silva", GROUPS[row["group"]],
                           number(row["composite_count_mean"], 6), f'{float(row["count_retention"])*100:.3f}%',
                           number(row["integrated_rate"], 6), "LOESS" if truth(row["loess_valid"]) else "Kernel"])
    report.table(["Matrix", "Unit", "Events / map", "Retained", "Integral", "Curve"], values,
                 [47, 108, 87, 67, 87, report.textwidth - 396], font=9)
    total = sum(len(x["refined"]) for x in data)
    valid = sum(truth(r["loess_valid"]) for x in data for r in x["refined"])
    error = max(float(r["integral_absolute_error"]) for x in data for r in x["refined"])
    report.paragraph(f"<b>{total}/{total} units</b> passed the collector's history, settings and integral checks; "
                     f"{valid}/{total} had valid exact-package LOESS. Maximum absolute intensity-integral error: {error:.3g}. "
                     "The curve column identifies the accepted estimator. All accepted intensities are finite and nonnegative; negative predictions are never clipped.", small=True)


def refined_figure_page(report: Report, data: dict) -> None:
    # Preserve the source figure's 270-mm width and 9-point labels on a larger page.
    report.start(f"{data['label']}: whole phenome", "Refined continuous-rate reconstruction", size=(297 * mm, 350 * mm))
    whole = next(x for x in data["refined"] if x["group"] == "whole_phenome")
    method = "Exact-package LOESS" if truth(whole["loess_valid"]) else "Kernel estimate (secondary LOESS invalid)"
    report.paragraph(f"{len(data['retained'])} retained characters; 100 selected histories; resolution 4,000; reflected pseudodata. "
                     f"{method}. Integrated intensity = {number(whole['integrated_rate'], 8)} composite events.", small=True)
    report.image(data["directory"] / "figures/pnhpp-refined-whole-phenome.png", 270 * mm)
    report.paragraph("Rates are <b>composite events per source time unit</b>. The coloured lineage profiles are not uncertainty limits. "
                     "Colour scales are local to the figure; rate magnitudes also reflect retained character counts. "
                     "Exact kernel endpoint diagnostics are separate from LOESS values sampled at bin endpoints.", small=True)
    report.paragraph("Residual differences at nodes can reflect grid timing, path-specific reflection and independent branch smoothing. "
                     "A plotted connector is not evidence of an instantaneous biological rate shift. The full figure PDF contains every group.", small=True)


def sources_page(report: Report, data: list[dict]) -> None:
    report.start("Scope, limits and reproducibility", "How to use this reading copy")
    report.subhead("What is conditional")
    report.paragraph("The mapping ranges condition on the supplied tree, selected Mk model and fitted rates. "
                     "They do not propagate tree, model-selection or parameter uncertainty. Primary nstarts = 0 does not guarantee a global optimum. "
                     "The fixed validation exercise did not replace the primary fits or remove its remaining warnings.")
    report.paragraph("The provisional independent-character treatment omits logical character dependencies and treats inapplicability as unknown. "
                     "Region assignments remain supplied in the primary analysis. The separate Savimatrix reassignment and strict-cutoff analyses "
                     "are sensitivities, not replacements chosen for a preferred result.")
    report.subhead("Time and continuous rates")
    report.paragraph("All axes use source time units because the calendar calibration units were not supplied. "
                     "Savimatrix includes a documented terminal rounding correction of at most 0.000002 units. "
                     "Analyses use the supplied standalone trees, not an obsolete embedded NEXUS tree.")
    report.paragraph("Positive root kernel estimates depend on reflected boundary support; they are not observations of events before the root. "
                     "Exact kernel root values must not be interpreted as exact LOESS root estimates. Numerical/GCV and near-singularity warnings "
                     "remain archived even when the predicted curves pass finite, nonnegative and integral checks.")
    report.subhead("Improvement does not imply continuity")
    retention = []
    exceptions = []
    for item in data:
        whole = next(r for r in item["refined"] if r["group"] == "whole_phenome")
        baseline = next(r for r in item["join_comparison"] if r["group"] == "whole_phenome" and r["method"] == "kernel")
        old_fraction = float(baseline["baseline_composite_count_mean"]) / float(whole["original_count_mean"])
        retention.append(f"{item['label']}: {100*old_fraction:.3f}% to {100*float(whole['count_retention']):.3f}%")
        for row in item["join_comparison"]:
            if row["method"] == "kernel" and truth(row["baseline_available"]):
                if float(row["refined_maximum_join"]) > float(row["baseline_maximum_join"]):
                    exceptions.append(f"{item['label']} {GROUPS[row['group']].lower()} ({number(row['baseline_maximum_join'], 4)} to "
                                      f"{number(row['refined_maximum_join'], 4)} composite events per source time unit)")
    report.paragraph("Whole-phenome composite-event retention increased with the finer grid (" + "; ".join(retention) + "). "
                     "The largest sampled kernel join did not improve universally: it increased for " + "; ".join(exceptions) + ". "
                     "These compare the same kernel quantity before and after refinement; no unavailable original LOESS result is invented.", small=True)
    report.subhead("Explore the complete results")
    report.paragraph("After unzipping the sharing package, open <b>index.html</b>. It provides the two matrix reports, searchable character "
                     "diagnostics, all-region trees, map-10 examples, cutoff and group sensitivities, all coefficients, CSV tables, and provenance. "
                     "This PDF is a selected reading copy. Full fitted/map RDS archives remain in the research repository and on Roihu.")
    report.subhead("Methods and source records")
    report.paragraph("<b>OntoPhylo devel:</b> pinned commit d1e6e05108cc243f0b8d317edc2fc2328fcde9f9. "
                     '<link href="https://github.com/sergeitarasov/ontophylo/tree/d1e6e05108cc243f0b8d317edc2fc2328fcde9f9" color="#1c5d85">Source repository</link>.', small=True)
    report.paragraph('<b>Method reference:</b> Porto et al. (2024), Methods in Ecology and Evolution, doi:10.1111/2041-210X.14283. '
                     '<link href="https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.14283" color="#1c5d85">Published paper</link>.', small=True)
    report.paragraph('<b>Authors\' pNHPP tutorial:</b> default reflected-pseudodata implementation and bandwidth/smoothing workflow. '
                     '<link href="https://github.com/diegosasso/ontophylo_tutorials/blob/main/ontophylo_tutorial3_app1_nhpp_rates.Rmd" color="#1c5d85">Tutorial source</link>. '
                     'The supplied Hymenoptera study and its archived code guided the primary protocol.', small=True)
    report.paragraph("<b>Project records:</b> analyses/reconstruction/README.md; protocol-inputs.md; pnhpp-refinement-protocol.md. "
                     "The final per-unit refinement manifests record histories, settings, counts, integral checks and hashes. "
                     "report-summary-source-checksums.csv identifies the exact local inputs used for this PDF.", small=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draft", action="store_true", help="Render first seven pages only, to /tmp; never write the final PDF")
    args = parser.parse_args()
    fonts()
    data = [load_dataset(x, final=not args.draft) for x in DATASETS]
    validation = rows(PROJECT / "results/validation/nested-five-starts/selected-model-comparison.csv")
    source(Path(__file__).resolve())
    output = Path("/private/tmp/spider-report-draft.pdf") if args.draft else ROOT / "report-summary.pdf"
    temporary = output.with_name("." + output.name + ".tmp")
    report = Report(temporary, args.draft)
    overview(report, data, validation)
    for item in data:
        character_page(report, item)
    correlation_page(report, data)
    neff_page(report, data)
    for item in data:
        acceleration_page(report, item)
    if not args.draft:
        refinement_page(report, data)
        for item in data:
            refined_figure_page(report, item)
        sources_page(report, data)
    report.finish()
    reader = PdfReader(temporary)
    assert len(reader.pages) == (7 if args.draft else 11)
    for page in reader.pages:
        text = page.extract_text()
        assert len(text) > 250
        assert "REPLACE" not in text and "placeholder" not in text.lower()
    for path, digest in SOURCES.items():
        assert sha(path) == digest, f"Source changed during rendering: {path}"
    os.replace(temporary, output)
    if not args.draft:
        manifest = ROOT / "report-summary-source-checksums.csv"
        with manifest.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["file", "sha256"])
            for path, digest in sorted(SOURCES.items()):
                writer.writerow([str(path.relative_to(PROJECT)), digest])
            writer.writerow([str(output.relative_to(PROJECT)), sha(output)])
    print(output)
    print(f"Pages: {len(reader.pages)}; bytes: {output.stat().st_size}")


if __name__ == "__main__":
    main()
