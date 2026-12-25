"""report.html -> report3.pdf.  python build.py WORKFOLDER

WORKFOLDER receives the figures (figures.py), the finished page and the browser's profile; only the PDF is written next to this folder.
Needs latex2mathml, pypdf, matplotlib and an installed Microsoft Edge or Chrome (used offline).
In report.html: $..$ is mathematics, <eq id> a displayed equation, {{label}} a kind of evidence, [[key]] a reference, @id a number of a section, figure, table or equation."""
import html
import pathlib
import re
import subprocess
import sys

from latex2mathml.converter import convert
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, TextStringObject

HERE = pathlib.Path(__file__).resolve().parent
BROWSERS = (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Google\Chrome\Application\chrome.exe")
TITLE = "What gravitational waves can and cannot tell about a compact object without a horizon"
STYLE = """
@page { size: A4; margin: 21mm 20mm 19mm 20mm; @bottom-center { content: counter(page); font: 9pt Cambria; color: #444 } @top-right { content: "Report 3"; font: 8pt "Segoe UI"; color: #777 } }
@page :first { @top-right { content: "" } }
* { box-sizing: border-box }
body { font: 10.4pt/1.42 Cambria, serif; color: #191919; margin: 0; hyphens: auto; -webkit-print-color-adjust: exact }
math { font-family: "Cambria Math"; hyphens: none }
p { margin: 0 0 6.5pt; orphans: 3; widows: 3 }
p.cont { margin-top: -2pt }
h1, h2, h3, .kicker, .by { font-family: "Segoe UI", sans-serif }
h1 { font-size: 20.5pt; line-height: 1.18; font-weight: 600; margin: 2pt 0 7pt; hyphens: none }
h2 { font-size: 14pt; line-height: 1.25; font-weight: 600; margin: 19pt 0 6pt; padding-bottom: 2.5pt; border-bottom: .8pt solid #257de0; break-after: avoid; hyphens: none }
h3 { font-size: 11pt; line-height: 1.3; font-weight: 600; margin: 12pt 0 4pt; break-after: avoid; hyphens: none }
h2 .n, h3 .n { color: #257de0; margin-right: 7pt }
.kicker { font-size: 9pt; color: #257de0; font-weight: 600; margin: 0 }
.by { font-size: 9.5pt; color: #444; margin: 0 0 4pt }
.lead { margin-bottom: 3pt; break-after: avoid }
ol, ul { margin: 0 0 7pt; padding-left: 16pt }
li { margin-bottom: 3.6pt }
ol.steps > li, ol.main > li { margin-bottom: 4.6pt }
.eq { display: flex; align-items: center; margin: 5pt 0 7pt; break-inside: avoid; break-before: avoid }
.eq .m { flex: 1; text-align: center }
.eq .no { width: 24pt; text-align: right }
.eq::before { content: ""; width: 24pt }
.tag { font: 600 7pt/1 "Segoe UI", sans-serif; border: .6pt solid #5f5f5f; color: #444; border-radius: 2.5pt; padding: .7pt 2.8pt 1.2pt; white-space: nowrap; vertical-align: .8pt }
.t-proved { background: #1d5fae; border-color: #1d5fae; color: #fff }
.t-numerical { border-color: #1d5fae; color: #1d5fae }
.t-in { background: #00785f; border-color: #00785f; color: #fff }
.qa { border-left: 2.4pt solid #257de0; padding: 1pt 0 1pt 9pt; margin: 2pt 0 8pt; break-inside: avoid }
.qa p { margin: 0 0 2.5pt }
.eco { background: #f3f5f8; padding: 6pt 8pt; border-radius: 2.5pt; break-inside: avoid }
figure { margin: 9pt 0 10pt; break-inside: avoid }
figure img { width: 100%; display: block }
figcaption, caption { font: 8.4pt/1.38 "Segoe UI", sans-serif; color: #333; hyphens: none }
figcaption { margin-top: 3.5pt }
.beside { display: flex; gap: 14pt; align-items: flex-start; break-inside: avoid; margin: 6pt 0 8pt }
.beside > * { flex: 1; margin: 0 }
caption { text-align: left; padding: 2pt 0 3pt }
.label { font-weight: 600 }
table { width: 100%; border-collapse: collapse; font: 8.4pt/1.36 "Segoe UI", sans-serif; margin: 9pt 0 10pt; hyphens: none; break-inside: avoid }
table.long { break-inside: auto }
thead { display: table-header-group }
th { text-align: left; font-weight: 600; border-bottom: .8pt solid #191919; padding: 2pt 6pt 2.5pt 0; vertical-align: bottom }
td { border-bottom: .4pt solid #cfd4da; padding: 2.6pt 6pt 3pt 0; vertical-align: top }
tr { break-inside: avoid }
table math { font-size: 9pt }
table.num td:not(:first-child), table.num th:not(:first-child) { white-space: nowrap }
table.glance td:first-child, table.terms td:first-child { white-space: nowrap }
table.terms td:first-child { font-weight: 600; padding-right: 10pt }
#tab-score th:nth-child(3) { width: 27% }
code { font: .9em Consolas, monospace; white-space: nowrap }
.one { white-space: nowrap }
a { color: inherit; text-decoration: none }
a.x { color: #1d5fae }
#app-refs { break-before: page; margin-top: 0 }
#refs { font-size: 8.6pt; line-height: 1.3; padding-left: 20pt; hyphens: none }
#refs li { margin-bottom: 1.2pt }
#refs a { white-space: nowrap }
#toc { font: 8.8pt/1.55 "Segoe UI", sans-serif; columns: 2; column-gap: 20pt; margin: 12pt 0 0; break-inside: avoid }
#toc a { display: flex; break-inside: avoid }
#toc .t { flex: 1; border-bottom: .5pt dotted #b9c0c8; margin-right: 5pt; padding-right: 4pt }
#toc .n { width: 16pt; color: #257de0; font-weight: 600 }
"""


def mathml(tex, block=False):
    """TeX to MathML, with the spacing of primes, slashes, signs and bars put right."""
    m = convert(tex.replace("&lt;", "<").replace("&gt;", ">"), display="block" if block else "inline")
    tight = 'lspace="0" rspace="0"'
    m = re.sub(r"<msup>(<mi>[^<]*</mi>)<mi>(&#x0203[23];)</mi></msup>", rf"<mrow>\1<mo {tight}>\2</mo></mrow>", m)
    m = m.replace("<mo>&#x0002F;</mo>", '<mo lspace="0.05em" rspace="0.05em">/</mo>').replace("<mi>&#x0007E;</mi>", "<mo>&#x0223C;</mo>")
    m = m.replace('<mo stretchy="false">&#x0007C;</mo>', f'<mo stretchy="false" {tight}>|</mo>')
    return re.sub(r"(<mo[^>]*>(?:&#x0003D;|&#x00028;|\[|,)</mo>)<mo>&#x02212;</mo>", rf'\1<mo form="prefix" {tight}>&#x02212;</mo>', m)


def page(source, figures, pages):
    """The finished page as one string; `pages` are the page numbers of the sections, found in the first pass."""
    s, number, title = source, {}, {}
    keys = {k: (a, t) for k, a, t in re.findall(r'<li data-key="(\w+)" data-arxiv="([^"]+)">(.*?)</li>', s, re.S)}
    order = []
    h2 = h3 = 0

    def heading(m):
        nonlocal h2, h3
        tag, more, key, text = m[1], m[2] or "", m[3], m[4]
        if "class" in more:
            number[key], title[key] = text.split(".")[0], ("", text)
            return m[0]
        h2, h3 = (h2 + 1, 0) if tag == "h2" else (h2, h3 + 1)
        no = f"{h2}" if tag == "h2" else f"{h2}.{h3}"
        number[key] = f"Section {no}"
        if tag == "h2":
            title[key] = (no, text)
        return f'<{tag} id="{key}"><span class="n">{no}</span>{text}</{tag}>'

    s = re.sub(r'<(h[23])( class="[a-z]+")? id="([\w-]+)">(.*?)</\1>', heading, s)
    for kind, pattern in (("Figure", r'<figure id="([\w-]+)"'), ("Table", r'<table id="([\w-]+)"'), ("", r'<eq id="([\w-]+)"')):
        for i, key in enumerate(re.findall(pattern, s), 1):
            number[key] = f"{kind} {i}" if kind else f"({i})"
    s = re.sub(r'<figure id="([\w-]+)" data-src="(\w+)"(.*?)><figcaption>', lambda m: f'<figure id="{m[1]}"{m[3]}><img src="{(figures/m[2]).as_uri()}.svg" alt=""><figcaption><span class="label">{number[m[1]]}.</span> ', s)
    s = re.sub(r'(<table id="([\w-]+)"[^>]*>\s*<caption>)', lambda m: f'{m[1]}<span class="label">{number[m[2]]}.</span> ', s)
    s = re.sub(r'<eq(?: id="([\w-]+)")?>(.*?)</eq>', lambda m: f'<div class="eq"{f" id={chr(34)}{m[1]}{chr(34)}" if m[1] else ""}><span class="m">{mathml(m[2], True)}</span><span class="no">{number.get(m[1], "")}</span></div>', s, flags=re.S)
    s = re.sub(r"\$(.+?)\$", lambda m: mathml(m[1]), s, flags=re.S)
    s = re.sub(r"(\d) %", "\\1\u00a0%", s)
    s = re.sub(r"\(?<math(?:(?!</math>).)*</math>[.,;:)]*", lambda m: f'<span class="one">{m[0]}</span>' if m[0][0] == "(" or m[0][-1] != ">" else m[0], s, flags=re.S)
    s = re.sub(r" (?=\{\{)", "\u00a0", s)
    s = re.sub(r"\{\{([\w ]+)\}\}", lambda m: f'<span class="tag t-{m[1].split()[0]}">{m[1]}</span>', s)

    def cite(m):
        for k in m[1].split(","):
            if k not in order:
                order.append(k)
        return "[" + ", ".join(f'<a class="x" href="#ref-{k}">{n}</a>' for n, k in sorted((order.index(k) + 1, k) for k in m[1].split(","))) + "]"

    s = re.sub(r"\[\[([\w,]+)\]\]", cite, s)
    assert set(order) == set(keys), set(order) ^ set(keys)
    refs = "\n".join(f'<li id="ref-{k}">{keys[k][1]}{"" if keys[k][1].endswith("?</i>") else "."} <a class="x" href="https://arxiv.org/abs/{keys[k][0]}">arXiv:{keys[k][0]}</a></li>' for k in order)
    s = re.sub(r'(<ol id="refs">).*?(</ol>)', lambda m: m[1] + refs + m[2], s, flags=re.S)
    s = re.sub(r"@((?:sec|fig|tab|eq|app)-[a-z]+)", lambda m: f'<a href="#{m[1]}">{number[m[1]].replace(" ", "&nbsp;")}</a>', s)
    lines = [f'<a href="#{k}"><span class="n">{n}</span><span class="t">{t}</span><span>{pages.get(k, "")}</span></a>' for k, (n, t) in title.items() if k != "sec-summary"]
    s = s.replace('<nav id="toc"></nav>', '<nav id="toc">' + "".join(lines) + "</nav>")
    left = re.findall(r"@(?:sec|fig|tab|eq)-|\$|\{\{|\[\[", s)
    assert not left, left
    return f'<!doctype html><html lang="en-GB"><head><meta charset="utf-8"><title>{TITLE}</title><style>{STYLE}</style></head><body>{s}</body></html>', title


def printed(work, text):
    source, out = work/"page.html", work/"page.pdf"
    source.write_text(text, encoding="utf-8")
    out.unlink(missing_ok=True)
    browser = next(b for b in BROWSERS if pathlib.Path(b).exists())
    subprocess.run([browser, "--headless=new", "--disable-gpu", "--no-first-run", "--disable-extensions", "--disable-sync", "--host-resolver-rules=MAP * ~NOTFOUND", "--allow-file-access-from-files",
                    f"--user-data-dir={work/'profile'}", "--no-pdf-header-footer", "--generate-pdf-document-outline", f"--print-to-pdf={out}", source.as_uri()], timeout=90, check=False, capture_output=True)
    return PdfReader(out)


def bookmarks(out, text):
    """The browser repeats number and title of a heading that follows a page break and leaves no space between them: the names are written again."""
    names = [(n, html.unescape(t)) for n, t in re.findall(r'<h[123][^>]*>(?:<span class="n">([\d.]+)</span>)?(.*?)</h[123]>', text, re.S)]

    def walk(item):
        while item:
            entry, (n, t) = item.get_object(), names.pop(0)
            assert re.sub(r"\s", "", entry["/Title"]) in {re.sub(r"\s", "", n * k + t * k) for k in (1, 2)}, (entry["/Title"], n, t)
            entry[NameObject("/Title")] = TextStringObject(f"{n}  {t}".strip())
            walk(entry.get("/First"))
            item = entry.get("/Next")

    walk(out._root_object["/Outlines"].get_object()["/First"])
    assert not names, names


def main():
    work = pathlib.Path(sys.argv[1]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    figures = work/"fig"
    if not (figures/"tide.svg").exists():
        subprocess.run([sys.executable, HERE/"figures.py", figures], check=True)
    source = (HERE/"report.html").read_text(encoding="utf-8")
    text, title = page(source, figures, {})
    for _ in range(4):                                                      # until the page numbers in the list of contents are right
        pdf, old = printed(work, text), text
        flat = [re.sub(r"\s+", "", p.extract_text()) for p in pdf.pages]
        where = {}
        for k, (n, t) in title.items():
            probe = re.sub(r"\s+", "", n + html.unescape(t))
            found = [i for i, p in enumerate(flat, 1) if probe in p]
            where[k] = found[-1] if found else ""
        text, _ = page(source, figures, where)
        if text == old:
            break
    out = PdfWriter(clone_from=pdf)
    bookmarks(out, text)
    out.add_metadata({"/Title": TITLE, "/Author": "Souhardya Talukdar", "/Subject": "Report 3: work since the comments on Report 2", "/Creator": "", "/Producer": ""})
    out.write(HERE.parent/"report3.pdf")
    print(len(pdf.pages), "pages", {k: v for k, v in where.items()})


if __name__ == "__main__":
    main()
