#!/usr/bin/env python3
"""Expanded portable report from completed scientific outputs; no inference.

Run with the bundled Python (ReportLab + pypdf), from any working directory.
Final mode requires both complete refinement manifests and validated figures.
--draft writes only the first seven pages to /tmp for layout review.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import os
import tempfile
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
from pypdf import PdfReader, PdfWriter, PageObject, Transformation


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
    def __init__(self, path: Path, draft: bool, footers: bool = True):
        self.canvas = canvas.Canvas(str(path), pagesize=A4, pageCompression=1)
        self.canvas.setTitle("Spider OntoPhylo: reconstruction and diagnostic reading copy")
        self.canvas.setAuthor("Spider OntoPhylo project")
        self.draft = draft
        self.footers = footers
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
        if self.footers:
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
                     "Trajectory plots, temporal-r distributions and strict/group sensitivities follow in this PDF.", small=True)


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
                     "This PDF includes the primary and sensitivity figure sets, detailed acceleration trees and all refined pNHPP units. "
                     "Searchable character records and machine-readable tables remain in the HTML package; full fitted/map RDS archives remain in the research repository and on Roihu.")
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


def scientific_guide(report: Report, title: str, kicker: str, paragraphs: list[tuple[str, str]]) -> None:
    report.start(title, kicker)
    for heading, paragraph in paragraphs:
        report.subhead(heading)
        report.paragraph(paragraph)


def load_extended_tables(data: dict) -> None:
    for key, file in {
        "branch_intervals": "summary/branch_correlation_intervals.csv",
        "temporal_intervals": "summary/temporal_correlation_intervals.csv",
        "bins": "summary/bins.csv", "threshold_effects": "report-threshold-sensitivity.csv",
        "branch_scales": "figures/branch-tree-colour-scales.csv",
    }.items():
        data[key] = rows(data["directory"] / file)
    summary_hash = sha(source(data["directory"] / "summary/reconstruction-summary.rds"))
    assert all(r["summary_sha256"] == summary_hash for r in data["branch_scales"])


def full_correlation_table(report: Report, data: dict) -> None:
    sensitivity = data["dataset"].endswith("group_sensitivity")
    report.start("All regional correlations", data["label"] + (" | reassigned groups" if sensitivity else " | primary supplied groups"))
    report.paragraph("<b>r of mean rates</b> is the correlation of mean branch rates used by the nominal test. "
                     "The map-r columns summarize correlations calculated separately from complete map histories. "
                     "They are a different estimand and are <b>not confidence limits for the correlation of mean rates</b>.", small=True)
    values = []
    counts = []
    for row in data["corr"]:
        interval = next(r for r in data["branch_intervals"] if r["group1"] == row["group1"] and r["group2"] == row["group2"])
        significant = row["p_bonferroni"] not in ("", "NA") and float(row["p_bonferroni"]) < .05
        values.append([f'{GROUPS[row["group1"]]} / {GROUPS[row["group2"]]}', row["n"],
                       number(row["r"], 3), number(row["p_nominal"], 3), number(row["p_bonferroni"], 3) + (" *" if significant else ""),
                       number(interval["lower_r"], 3), number(interval["median_r"], 3), number(interval["upper_r"], 3)])
        counts.append(int(interval["n_defined"]))
    report.table(["Pair", "n", "r of mean rates", "Nom. P", "Bonf. P", "Map-r 2.5%", "Map-r median", "Map-r 97.5%"],
                 values, [138, 22, 54, 55, 55, 57, 57, report.textwidth - 438], font=9)
    report.paragraph(f"* Bonferroni-adjusted P &lt; 0.05. Defined map correlations: {min(counts)}-{max(counts)} of 1,000 per pair. "
                     "The following matrix plots colour only significant cells; all signed coefficients remain visible. "
                     "These nominal tests retain the paper's assumptions and do not correct phylogenetic dependence among branches.", small=True)


def temporal_tables(report: Report, data: dict) -> None:
    sensitivity = data["dataset"].endswith("group_sensitivity")
    report.start("Temporal comparisons", data["label"] + (" | reassigned groups" if sensitivity else " | primary supplied groups"))
    bins = data["bins"]
    last_upper = max(float(r["upper"]) for r in bins)
    report.paragraph(f"Tests use {len(bins)} complete, nonoverlapping 20-unit bins from 0 to {last_upper:g} source units "
                     "before the present. The older partial interval is omitted; the 1,000 plotting-grid points are not independent observations. "
                     "Both variables are regressed on bin midpoint for detrended tests, with n - 3 nominal degrees of freedom.", small=True)
    values = []
    intervals = []
    for row in data["temporal"]:
        if row["variant"] not in ("primary", "strict_cutoff"):
            continue
        variant = "Inclusive" if row["variant"] == "primary" else "Strict"
        metric = "Neff+" if row["metric"] == "Neff_plus" else "Pc"
        method = "Ordinary" if row["method"] == "ordinary" else "Detrended"
        values.append([variant, metric, method, row["n"], row["df"], number(row["r"], 3),
                       number(row["p_nominal"], 3), number(row["p_bonferroni"], 3)])
        interval = next(r for r in data["temporal_intervals"] if all(r[k] == row[k] for k in ("variant", "metric", "method")))
        intervals.append([variant, metric, method, f'{interval["n_defined"]}/{interval["n_maps"]}',
                          number(interval["lower_r"], 3), number(interval["median_r"], 3), number(interval["upper_r"], 3)])
    report.subhead("Correlations of mean binned trajectories")
    report.table(["Cutoff", "Metric", "Method", "n", "df", "r(mean)", "Nominal P", "Bonf. P"], values,
                 [57, 42, 75, 24, 24, 65, 81, report.textwidth - 368])
    report.subhead("Distribution across complete map histories")
    report.table(["Cutoff", "Metric", "Method", "Defined", "r 2.5%", "r median", "r 97.5%"], intervals,
                 [57, 42, 75, 78, 71, 72, report.textwidth - 395])
    report.paragraph("Map-wise r distributions and r of the mean trajectory can differ. The accompanying histograms show the former "
                     "and mark the latter with a solid line; a dashed line marks zero. Map-wise P values are not averaged into a test "
                     "or interpreted as hypothesis probabilities. Detrending is not a correction for temporal autocorrelation.", small=True)


def sensitivity_summary(report: Report, data: list[dict], alternative: dict) -> None:
    report.start("Cutoff and grouping sensitivity", "Same maps and primary fits | Explicit alternatives")
    report.paragraph("The primary cutoff is inclusive (rate &gt;= q95); the strict sensitivity uses rate &gt; q95. "
                     "This removes both zero-cutoff and positive-cutoff ties. Neither rule alters the branch rates or the regional correlation tests. "
                     "The threshold-comparison curves display means without uncertainty bands; primary mapping intervals are shown in the trajectory figures.")
    values = []
    for item in data:
        for row in item["threshold_effects"]:
            values.append([item["label"], "Neff+" if row["metric"] == "Neff_plus" else "Pc",
                           number(row["present_primary_mean"], 4), number(row["present_strict_mean"], 4),
                           number(row["present_reduction_percent"], 4) + "%",
                           number(row["maximum_absolute_mean_difference"], 4), row["changed_map_trajectories"]])
    report.table(["Dataset", "Metric", "Present inclusive", "Present strict", "Reduction", "Max. mean difference", "Changed maps"], values,
                 [83, 39, 77, 67, 65, 87, report.textwidth - 418])
    report.paragraph("Present reduction = 100 x (inclusive - strict) / inclusive. Maximum mean difference is over the plotting grid; "
                     "changed maps count complete trajectories with any metric difference. These are descriptive sensitivities, not additional tests.", small=True)
    report.subhead("Savimatrix: supplied versus reassigned groups")
    report.paragraph("CH223 moves from prosoma to abdomen and CH225 from prosoma to legs. CH224 was already excluded for one observed state, "
                     "so its suggested reassignment contributes no rate. Retained group counts become 147, 19, 31, 9, 19 and 6. "
                     "The whole phenome and the histories are unchanged; zero-cutoff abdomen cases fall from 97 to two. The four significant regional pairs remain the same.")
    comparison = rows(data[0]["directory"] / "report-group-threshold-sensitivity.csv")
    values = []
    for row in comparison:
        if row["scenario"] != "reassigned":
            continue
        values.append(["Neff+" if row["metric"] == "Neff_plus" else "Pc", number(row["present_mean"], 5),
                       number(row["present_difference_from_primary"], 4), number(row["maximum_absolute_mean_difference"], 4),
                       row["changed_map_trajectories"]])
    report.table(["Metric", "Reassigned present mean", "Present difference", "Max. absolute mean difference", "Changed maps"], values,
                 [48, 113, 104, 139, report.textwidth - 404])
    report.paragraph("The subsequent sensitivity pages are labelled 'Savimatrix reassigned groups' in their footers and bookmarks. "
                     "They include the alternative branch trees, marginal rates, Neff+/Pc trajectories, correlations and temporal-r distributions. "
                     "The separate group/cutoff comparison directly overlays the mean metric curves.", small=True)


def refined_join_table(report: Report, data: dict) -> None:
    report.start("Continuous-rate numerical checks", data["label"] + " | kernel and LOESS kept distinct")
    report.paragraph("These are numerical diagnostics, not biological effect sizes. Kernel columns compare the largest absolute "
                     "sampled parent-to-child plotting join before and after refinement, divided by that method's maximum rate. "
                     "The LOESS column uses the refined sampled joins; it is not an exact endpoint discontinuity.", small=True)
    values = []
    for row in data["refined"]:
        group = row["group"]
        kernel = next(r for r in data["join_comparison"] if r["group"] == group and r["method"] == "kernel")
        loess = next(r for r in data["join_comparison"] if r["group"] == group and r["method"] == "loess")
        values.append([GROUPS[group], f'{100*float(kernel["baseline_join_fraction_of_maximum_rate"]):.3f}%',
                       f'{100*float(kernel["refined_join_fraction_of_maximum_rate"]):.3f}%',
                       f'{100*float(loess["refined_join_fraction_of_maximum_rate"]):.3f}%',
                       number(row["maximum_exact_kernel_node_jump"], 4)])
    report.table(["Unit", "Old kernel join / max", "Refined kernel join / max", "Refined LOESS join / max", "Exact kernel node jump"], values,
                 [121, 92, 96, 105, report.textwidth - 414])
    report.paragraph("Exact kernel endpoint values are evaluated from the same raw kernel and its normalization. "
                     "The LOESS curve is available at bin endpoints; exact kernel root values are not spliced into it. "
                     "A connector between the final parent bin and first child bin spans different times. Finer grids and reflection do not guarantee node continuity.")
    report.paragraph("All refined units passed the fixed finite/nonnegative and integral criteria with the exact package LOESS. "
                     "GCV and near-singularity warnings remain in the manifests. The older resolution-500 outputs and their failed LOESS attempts "
                     "remain available through the HTML reports as historical comparisons; they are not presented as current reconstructions.")


def build_expanded(output: Path, data: list[dict], validation: list[dict]) -> tuple[int, list[dict]]:
    """Assemble source PDF pages as vectors without scaling or changing plots."""
    for item in data:
        load_extended_tables(item)
    alternative = {"dataset": "savimatrix_group_sensitivity", "label": "Savimatrix group-reassignment sensitivity",
                   "directory": ROOT / "savimatrix_group_sensitivity"}
    for key, file in {"corr": "summary/branch_correlations.csv", "temporal": "summary/temporal_correlations.csv"}.items():
        alternative[key] = rows(alternative["directory"] / file)
    load_extended_tables(alternative)
    source(PROJECT / "analyses/reconstruction/pnhpp-refinement-protocol.md")
    entries = []
    chapters = ["Overview and character diagnostics", "Primary branch-specific and marginal rates",
                "Regional correlations", "Neff+, Pc and temporal comparisons", "Cutoff and grouping sensitivities",
                "Acceleration trees", "Refined pNHPP reconstructions", "Limits and reproducibility"]
    with tempfile.TemporaryDirectory(prefix="spider-expanded-pdf-") as temporary_directory:
        temp = Path(temporary_directory)
        narrative_path = temp / "narrative.pdf"
        report = Report(narrative_path, False, footers=False)

        def narrative(section, dataset, title, function, *arguments):
            first = report.page
            function(report, *arguments)
            assert report.page == first + 1
            entries.append({"section": section, "dataset": dataset, "title": title, "path": narrative_path,
                            "pages": [first], "kind": "narrative"})

        def figure(section, item, filename, title):
            path = source(item["directory"] / "figures" / filename)
            pdf = PdfReader(path)
            count = len(pdf.pages)
            if filename == "branch-rate-trees.pdf":
                assert count == len(item["branch_scales"])
            if filename == "pnhpp-refined-trees-and-profiles.pdf":
                assert count == len(item["refined"])
            entries.append({"section": section, "dataset": item["label"], "title": title,
                            "path": path, "pages": list(range(count)), "kind": "scientific_figure"})

        narrative(chapters[0], "Both matrices", "Data, retention and rate QC", overview, data, validation)
        narrative(chapters[0], "Both matrices", "How to read character diagnostics", scientific_guide,
                  "Character-rate diagnostics", "Two rate estimands | Conditional map distributions", [
            ("Fitted-Q versus mapped rate", "The following vector figures show each quantity before and after its own rate filter. "
             "The fitted-Q statistic is one selected-model value per character. The mapped statistic is the mean total changes divided by summed branch durations."),
            ("Mapping intervals", "For each mapped character, 1,000 saved histories provide means, medians, 2.5th and 97.5th percentiles, SD and CV. "
             "These conditional mapping ranges are distinct from uncertainty in Q or model selection. Unmapped values are NA, not zero; CV is undefined when its mean is zero."),
            ("Complete character records", "The PDF retains the complete rate-QC explanation and distribution figures. The searchable HTML character tables contain "
             "every supplied character, its selected model, candidate AICc, flags and mapping summaries; the CSV files preserve those exact values."),
        ])
        for item in data:
            figure(chapters[0], item, "character-rate-distributions.pdf", "Fitted-Q and mapped-rate distributions")

        narrative(chapters[1], "Both matrices", "Branch-specific versus marginal rates", scientific_guide,
                  "Rates on branches and through time", "Primary individual-character changes | 1,000 maps", [
            ("Branch-specific trees", "Each branch rate is summed mapped character changes divided by that branch's duration. Tree colours show means across conditional maps. "
             "Every dataset begins with its whole phenome and then each supplied group. Topology and branch lengths are preserved. "
             "The branch-colour plots do not show mapping uncertainty."),
            ("Marginal rates", "At each time slice and within each complete map, branch rates are averaged across the lineages active at that time. "
             "The marginal-rate figures summarize these trajectories over maps. Bands are central 95% conditional mapping intervals. "
             "The whole phenome and every body-region group are included. These original 1,000-map summaries can be stepwise as the set of active branches changes; "
             "they are distinct from the refined continuous pNHPP/LOESS profiles."),
            ("Absolute scales and group size", "The whole phenome is the unique union of retained characters. Rates are sums, not rates divided by character count, "
             "and therefore depend on group size. Each tree or marginal panel has its own absolute-rate scale. Legend ticks show actual rates even when colour spacing is logarithmic. "
             "Ages use source time units, not an independently verified calendar scale."),
            ("Different from pNHPP", "These branch and marginal rates count individual-character changes. The later pNHPP section instead describes intensities of "
             "composite-state events in 100 selected discretized histories. Its continuous branch profiles are a separate reconstruction."),
        ])
        for item in data:
            figure(chapters[1], item, "branch-rate-trees.pdf", "Primary mean branch-rate trees: whole phenome and all groups")
            figure(chapters[1], item, "body-region-rates.pdf", "Primary marginal rates: whole phenome and all groups")

        narrative(chapters[2], "Both matrices", "Significant pairs and group composition", correlation_page, data)
        for item in data:
            narrative(chapters[2], item["label"], "All coefficients and map-r intervals", full_correlation_table, item)
            figure(chapters[2], item, "body-region-correlations.pdf", "All coefficients; significant-only colour and asterisks")

        narrative(chapters[3], "Both matrices", "q95 cutoff, Neff+ and Pc definitions", neff_page, data)
        for item in data:
            figure(chapters[3], item, "phenome-neff-pc.pdf", "Whole-phenome marginal rate, Neff+ and Pc with conditional intervals")
            narrative(chapters[3], item["label"], "Temporal tests and complete-history r intervals", temporal_tables, item)
            figure(chapters[3], item, "temporal-correlations.pdf", "Distribution of temporal r over complete map histories")

        narrative(chapters[4], "Both matrices", "Threshold and reassignment comparisons", sensitivity_summary, data, alternative)
        for item in data:
            figure(chapters[4], item, "threshold-sensitivity.pdf", "Inclusive versus strict cutoff: mean Neff+ and Pc")
        figure(chapters[4], data[0], "group-threshold-sensitivity.pdf", "Supplied groups, strict cutoff and reassigned groups")
        for file, title in [
            ("branch-rate-trees.pdf", "Reassigned groups: all branch-rate trees"),
            ("body-region-rates.pdf", "Reassigned groups: marginal rates"),
            ("phenome-neff-pc.pdf", "Reassigned groups: whole phenome, Neff+ and Pc intervals"),
        ]:
            figure(chapters[4], alternative, file, title)
        narrative(chapters[4], alternative["label"], "Reassigned groups: regional coefficients and map-r intervals", full_correlation_table, alternative)
        figure(chapters[4], alternative, "body-region-correlations.pdf", "Reassigned groups: significant-only correlation colour")
        narrative(chapters[4], alternative["label"], "Reassigned groups: temporal comparisons", temporal_tables, alternative)
        figure(chapters[4], alternative, "temporal-correlations.pdf", "Reassigned groups: temporal-r distributions")
        figure(chapters[4], alternative, "threshold-sensitivity.pdf", "Reassigned groups: inclusive versus strict cutoff")

        narrative(chapters[5], "Both matrices", "How to read accelerated-branch trees", scientific_guide,
                  "Acceleration on the supplied trees", "Inclusive primary rule | Strict sensitivity | Separate whole phenome", [
            ("Frequency and binary classification", "Each elementary group has two detailed primary pages: branch acceleration frequency over 1,000 conditional maps, "
             "then an explicit binary tree for the preselected map 10 with its numerical cutoff. Frequency is conditional classification stability, not a significance probability. "
             "The rule is applied within each group/map; it is not applied to mean rates."),
            ("Whole-phenome comparison", "The separate whole-phenome pages apply q95 to each complete whole-phenome branch-rate history. "
             "They are comparison trees only: whole-phenome acceleration is never an extra dimension in Neff+/Pc patterns."),
            ("Strict sensitivity", "Strict-cutoff frequency pages are included for groups whose classification changes when ties are removed. "
             "Savimatrix abdomen is particularly sensitive because 97 nonconstant primary maps have q95 = 0. Constant vectors remain unclassified. "
             "The primary masks and numerical analyses are unchanged."),
        ])
        for item in data:
            figure(chapters[5], item, "accelerated-branches-overview.pdf", "Primary acceleration-frequency overview")
            figure(chapters[5], item, "accelerated-branches-primary.pdf", "Taxon-labelled primary frequencies and binary map-10 trees")
            figure(chapters[5], item, "accelerated-branches-whole-phenome-reference.pdf", "Whole-phenome comparison: frequency and binary map 10")
            figure(chapters[5], item, "accelerated-branches-strict-sensitivity.pdf", "Strict-cutoff acceleration-frequency sensitivity")

        narrative(chapters[6], "Both matrices", "Refined pNHPP methods, counts and validation", refinement_page, data)
        for item in data:
            figure(chapters[6], item, "pnhpp-refined-trees-and-profiles.pdf", "Refined pNHPP: whole phenome and every group")
            narrative(chapters[6], item["label"], "Kernel/LOESS node-join diagnostic comparison", refined_join_table, item)
        narrative(chapters[7], "Both matrices", "Limits, historical comparisons and sources", sources_page, data)
        report.finish()

        # Two front-matter pages allow stable ranges and actual-page navigation.
        next_page = 3
        chapter_ranges = {}
        for entry in entries:
            entry["first"] = next_page
            entry["last"] = next_page + len(entry["pages"]) - 1
            chapter_ranges.setdefault(entry["section"], [next_page, next_page])[1] = entry["last"]
            next_page = entry["last"] + 1
        total_pages = next_page - 1
        contents_path = temp / "contents.pdf"
        contents = Report(contents_path, False, footers=False)
        contents.start("Spider OntoPhylo: complete figures", "Expanded report | 2 December 2026")
        contents.paragraph(f"This {total_pages}-page report includes both datasets' primary branch-specific and marginal rates, phenomic metrics, "
                           "correlations, sensitivities, acceleration trees and all refined pNHPP units. Imported scientific figures retain their original vector content and physical size.")
        contents.table(["Section", "Pages"], [[chapter, f"{bounds[0]}-{bounds[1]}"] for chapter, bounds in chapter_ranges.items()],
                       [contents.textwidth - 70, 70], font=10)
        contents.subhead("Read the quantities separately")
        contents.paragraph("<b>Branch-specific rates:</b> individual-character changes per branch duration. <b>Marginal rates:</b> their average over lineages "
                           "active at each time slice. <b>Neff+ and Pc:</b> summaries of group-wise acceleration patterns. <b>pNHPP:</b> continuous composite-event intensity "
                           "from the fixed 100-history subset. These are distinct quantities.")
        contents.paragraph("Bands and complete-history distributions describe conditional mapping variability. They do not propagate tree or fitted-parameter uncertainty. "
                           "Correlations of mean trajectories and distributions of per-history correlations are presented separately. Whole-phenome acceleration never adds an extra pattern bit.")
        contents.paragraph("Use the PDF bookmarks to navigate to a dataset, figure set or individual tree. Page numbers below each imported figure refer to this expanded report. "
                           "The original 11-page reading copy is preserved in the project archive.", small=True)
        contents.start("Coverage and navigation", "What is included | How the alternatives are labelled")
        coverage = [
            ["Primary branch-rate trees", "7 pages: whole + 6 groups", "8 pages: whole + 7 groups"],
            ["Marginal-rate panels", "Whole + all 6 groups", "Whole + all 7 groups"],
            ["Neff+ / Pc / whole phenome", "Trajectories with map intervals", "Trajectories with map intervals"],
            ["Region correlations", "All 15 pairs; only significant cells coloured", "All 21 pairs; only significant cells coloured"],
            ["Temporal comparisons", "Four complete bins; tests + map-r distributions", "Five complete bins; tests + map-r distributions"],
            ["Cutoff sensitivity", "Inclusive versus strict", "Inclusive versus strict"],
            ["Grouping sensitivity", "Separate reassigned-group figure set", "No reassignment analysis"],
            ["Detailed acceleration trees", "6 groups + whole comparison + strict sensitivity", "7 groups + whole comparison + strict sensitivity"],
            ["Refined pNHPP", "7 units; valid exact-package LOESS", "8 units; valid exact-package LOESS"],
        ]
        contents.table(["Material", "Savimatrix", "Silva-Moreira"], coverage,
                       [contents.textwidth * .31, contents.textwidth * .345, contents.textwidth * .345])
        contents.paragraph("<b>Primary versus grouping sensitivity:</b> primary figures use supplied partitions. Reassigned Savimatrix pages are identified in section headings, "
                           "bookmarks and page footers; they are not silently substituted for the primary results.")
        contents.paragraph("<b>Still in the HTML package:</b> searchable per-character records, machine-readable source tables, code/provenance and historical resolution-500 "
                           "pNHPP comparisons. Failed historical LOESS estimates are not duplicated as current reconstructions. Open index.html for those resources.")
        contents.paragraph("<b>Coverage manifest:</b> report-summary-contents.csv records each source PDF/page, its section and final page number. "
                           "report-summary-source-checksums.csv records the exact source bytes. No new fitting, mapping or smoothing was performed for this expanded report.", small=True)
        contents.finish()

        writer = PdfWriter()
        writer.add_metadata({"/Title": "Spider OntoPhylo: expanded results and figures", "/Author": "Spider OntoPhylo project",
                             "/Subject": "Primary branch and marginal rates, phenomic metrics, sensitivities, acceleration and refined pNHPP"})
        page_manifest = []
        current_page = 0
        current_section = None
        section_bookmark = None
        expected_destinations = []
        all_entries = [{"section": "Contents", "dataset": "Both matrices", "title": "Contents and coverage", "path": contents_path,
                        "pages": [0, 1], "kind": "narrative"}] + entries
        for entry in all_entries:
            reader = PdfReader(entry["path"])
            figure_bookmark = None
            for source_page in entry["pages"]:
                original = reader.pages[source_page]
                assert int(original.get("/Rotate", 0)) == 0
                width, height = float(original.mediabox.width), float(original.mediabox.height)
                footer_height = 24.0
                assembled = PageObject.create_blank_page(width=width, height=height + footer_height)
                assembled.merge_transformed_page(original, Transformation().translate(0, footer_height))
                current_page += 1
                footer = io.BytesIO()
                label = f'{entry["dataset"]} | {entry["section"]}'
                overlay = canvas.Canvas(footer, pagesize=(width, height + footer_height))
                overlay.setStrokeColor(colors.HexColor("#d4dfe5"))
                overlay.line(13, 23, width - 13, 23)
                overlay.setFont("Arial", 8.5)
                overlay.setFillColor(GREY)
                assert pdfmetrics.stringWidth(label, "Arial", 8.5) < width - 75
                overlay.drawString(13, 9, label)
                overlay.drawRightString(width - 13, 9, str(current_page))
                overlay.showPage()
                overlay.save()
                footer.seek(0)
                assembled.merge_page(PdfReader(footer).pages[0])
                writer.add_page(assembled)
                # Destinations must be created only after their page exists.
                if figure_bookmark is None:
                    if current_section != entry["section"]:
                        section_bookmark = writer.add_outline_item(entry["section"], current_page - 1)
                        expected_destinations.append((entry["section"], current_page - 1))
                        current_section = entry["section"]
                    figure_title = f'{entry["dataset"]}: {entry["title"]}'
                    figure_bookmark = writer.add_outline_item(figure_title, current_page - 1, parent=section_bookmark)
                    expected_destinations.append((figure_title, current_page - 1))
                if len(entry["pages"]) > 1:
                    line = next((x.strip() for x in original.extract_text().splitlines() if x.strip()), "Figure")
                    page_title = f'Page {current_page}: {line[:100]}'
                    writer.add_outline_item(page_title, current_page - 1, parent=figure_bookmark)
                    expected_destinations.append((page_title, current_page - 1))
                is_source = entry["kind"] == "scientific_figure"
                page_manifest.append({"section": entry["section"], "dataset": entry["dataset"], "description": entry["title"],
                    "kind": entry["kind"], "source_pdf": str(entry["path"].relative_to(PROJECT)) if is_source else "",
                    "source_page": source_page + 1 if is_source else "", "final_page_start": current_page,
                    "final_page_end": current_page, "source_sha256": SOURCES[entry["path"]] if is_source else SOURCES[Path(__file__).resolve()],
                    "source_width_pt": width, "source_height_pt": height, "figure_scale": 1})
        assert current_page == total_pages
        # Lossless compression keeps the imported vectors practical to share.
        for page in writer.pages:
            page.compress_content_streams()
        writer.compress_identical_objects(remove_duplicates=True, remove_unreferenced=True)
        with output.open("wb") as stream:
            writer.write(stream)
        check = PdfReader(output)
        assert len(check.pages) == total_pages
        actual_destinations = []
        def verify_outline(items):
            for item in items:
                if isinstance(item, list):
                    verify_outline(item)
                else:
                    destination = check.get_destination_page_number(item)
                    assert destination is not None and 0 <= destination < total_pages
                    actual_destinations.append((item.title, destination))
        verify_outline(check.outline)
        assert actual_destinations == expected_destinations
        for record, page in zip(page_manifest, check.pages):
            assert abs(float(page.mediabox.width) - record["source_width_pt"]) < 1e-6
            assert abs(float(page.mediabox.height) - record["source_height_pt"] - 24) < 1e-6
            assert len(page.extract_text().strip()) > 60
        return total_pages, page_manifest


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
    contents_rows = []
    if args.draft:
        report = Report(temporary, True)
        overview(report, data, validation)
        for item in data:
            character_page(report, item)
        correlation_page(report, data)
        neff_page(report, data)
        for item in data:
            acceleration_page(report, item)
        report.finish()
        expected_pages = 7
    else:
        expected_pages, contents_rows = build_expanded(temporary, data, validation)
    reader = PdfReader(temporary)
    assert len(reader.pages) == expected_pages
    for page in reader.pages:
        text = page.extract_text()
        assert len(text) > 60
        assert "REPLACE" not in text and "placeholder" not in text.lower()
    for path, digest in SOURCES.items():
        assert sha(path) == digest, f"Source changed during rendering: {path}"
    os.replace(temporary, output)
    if not args.draft:
        coverage = ROOT / "report-summary-contents.csv"
        with coverage.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(contents_rows[0]))
            writer.writeheader()
            writer.writerows(contents_rows)
        source(coverage)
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
