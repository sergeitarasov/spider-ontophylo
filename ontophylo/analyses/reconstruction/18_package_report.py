"""Package the completed HTML reports and linked figures/tables for offline sharing.

Run from the repository root or ontophylo/. Full R objects and computation
checkpoints remain in the research repository. The archive is not sent anywhere.
"""
from __future__ import annotations

import csv
import hashlib
from html.parser import HTMLParser
import re
from pathlib import Path
import tempfile
from urllib.parse import unquote, urlsplit
import zipfile


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key in ("href", "src") and value:
                self.links.append(value)


def local_target(document, link, project):
    url = urlsplit(link)
    if url.scheme or url.netloc or not url.path:
        return None
    target = (document.parent / unquote(url.path)).resolve()
    if not target.is_relative_to(project):
        raise ValueError(f"Link leaves the project: {document}: {link}")
    if not target.is_file():
        raise FileNotFoundError(f"Broken report link: {document}: {link}")
    return target


def share_html(text):
    # Keep the downloadable scientific tables, while explicitly identifying the
    # omitted full reconstruction archive. Never leave a broken RDS hyperlink.
    def omit_archive(match):
        url = urlsplit(match.group(2))
        if not url.scheme and Path(url.path).suffix.lower() == ".rds":
            return match.group(3) + " <small>(R archive retained in the research repository)</small>"
        return match.group(0)
    return re.sub(r'<a\b[^>]*\bhref=([\"\x27])([^\"\x27]+)\1[^>]*>(.*?)</a>',
                  omit_archive, text, flags=re.IGNORECASE | re.DOTALL)


def make_package():
    project = Path.cwd()
    if not (project / "ontophylo.Rproj").exists():
        project = project / "ontophylo"
    project = project.resolve()
    entry = project / "results/reconstruction/report.html"
    if not entry.is_file():
        raise FileNotFoundError(entry)
    destination = project / "results/sharing"
    destination.mkdir(parents=True, exist_ok=True)
    title = "spider-ontophylo-report-2026-12-02"
    archive_path = destination / (title + ".zip")
    allowed = {".html", ".png", ".jpg", ".jpeg", ".svg", ".pdf", ".csv", ".md", ".txt", ".css"}
    pending = [entry]
    content = {}
    while pending:
        source = pending.pop()
        relative = source.relative_to(project)
        if relative in content:
            continue
        if source.suffix.lower() not in allowed:
            raise ValueError(f"Unexpected report attachment: {relative}")
        data = source.read_bytes()
        links = []
        if source.suffix.lower() == ".html":
            text = share_html(data.decode("utf-8"))
            parser = Links()
            parser.feed(text)
            links = parser.links
            data = text.encode("utf-8")
        elif source.suffix.lower() == ".md":
            links = re.findall(r'\[[^\]]*\]\(([^ )]+)(?: +[^)]*)?\)', data.decode("utf-8"))
        content[relative] = data
        for link in links:
            target = local_target(source, link, project)
            if target is not None:
                pending.append(target)

    # The first file is a real overview with embedded figures, not a redirect.
    overview = content[entry.relative_to(project)].decode("utf-8")
    def relocate(match):
        value = match.group(3)
        url = urlsplit(value)
        if not url.scheme and not url.netloc and url.path:
            target = (entry.parent / unquote(url.path)).resolve()
            value = target.relative_to(project).as_posix()
            if url.query:
                value += "?" + url.query
            if url.fragment:
                value += "#" + url.fragment
        return match.group(1) + match.group(2) + value + match.group(2)
    overview = re.sub(r'(\b(?:href|src)=)([\"\x27])([^\"\x27]+)\2', relocate, overview)
    content[Path("index.html")] = overview.encode("utf-8")
    content[Path("OPEN_FIRST.txt")] = (
        "Spider OntoPhylo reports - 2 December 2026\n\n"
        "1. Extract the entire ZIP into one folder.\n"
        "2. Open index.html in a web browser.\n"
        "3. Follow the links to each matrix report, character tables and PDFs.\n\n"
        "For one expanded reading document, open\n"
        "results/reconstruction/report-summary.pdf. It includes the branch-rate\n"
        "trees, marginal rate trajectories, Neff+, Pc and the other result figures.\n\n"
        "Report text, figures and numerical tables work offline. Literature links\n"
        "need an internet connection. If a phone's ZIP preview does not open HTML,\n"
        "extract the folder first or use a computer. PDFs are also supplied.\n\n"
        "All characters were analysed independently. Source dating units are not\n"
        "confirmed. The reports explain numerical diagnostics, rate filters,\n"
        "mapping uncertainty and the acceleration-cutoff sensitivity.\n\n"
        "Large R objects, raw matrices, fitted-model and stochastic-map archives\n"
        "are retained in the research repository and are not in this report ZIP.\n"
    ).encode("utf-8")

    # Validate all portable HTML links after rewriting, including the entry page.
    for relative, data in content.items():
        if relative.suffix.lower() != ".html":
            continue
        parser = Links()
        parser.feed(data.decode("utf-8"))
        for link in parser.links:
            url = urlsplit(link)
            if url.scheme or url.netloc or not url.path:
                continue
            target = (project / relative.parent / unquote(url.path)).resolve()
            if not target.is_relative_to(project) or target.relative_to(project) not in content:
                raise ValueError(f"Missing portable attachment: {relative}: {link}")

    with tempfile.TemporaryDirectory(dir=destination) as temporary:
        temporary = Path(temporary)
        checksum_file = temporary / "FILES.csv"
        with checksum_file.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["file", "bytes", "sha256"])
            for relative in sorted(content):
                data = content[relative]
                writer.writerow([relative.as_posix(), len(data), hashlib.sha256(data).hexdigest()])
        content[Path("FILES.csv")] = checksum_file.read_bytes()
        temporary_zip = temporary / archive_path.name
        with zipfile.ZipFile(temporary_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
            for relative in sorted(content):
                archive.writestr(title + "/" + relative.as_posix(), content[relative])
        with zipfile.ZipFile(temporary_zip) as archive:
            if archive.testzip() is not None:
                raise ValueError("ZIP integrity check failed")
            if len(archive.namelist()) != len(content):
                raise ValueError("ZIP file count differs from the checked attachments")
        temporary_zip.replace(archive_path)
    checksum = hashlib.sha256(archive_path.read_bytes()).hexdigest()
    (destination / (title + ".sha256")).write_text(checksum + "  " + archive_path.name + "\n")
    print(f"Validated {len(content)} files and every internal HTML link.")
    print(f"ZIP: {archive_path} ({archive_path.stat().st_size / 1e6:.2f} MB)")
    print(f"SHA256: {checksum}")


if __name__ == "__main__":
    make_package()
