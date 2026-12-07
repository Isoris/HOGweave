"""Markdown (headings, paragraphs, lists, tables, code blocks, bold, code spans) -> PDF with PyMuPDF. Arial-like sans, 10 pt.

    python docs/md_to_pdf.py MANUAL.md MANUAL.pdf
"""
import html
import re
import sys


def inline(t):
    t = html.escape(t, quote=False)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"(?<![\w*])\*([^*\s][^*]*)\*(?![\w*])", r"<i>\1</i>", t)
    return t


def to_html(md):
    out, lines, i = [], md.splitlines(), 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("```"):
            j = i + 1
            block = []
            while j < len(lines) and not lines[j].startswith("```"):
                block.append(html.escape(lines[j], quote=False)); j += 1
            out.append("<pre>" + "\n".join(block) + "</pre>")
            i = j + 1
        elif ln.startswith("#"):
            n = len(ln) - len(ln.lstrip("#"))
            out.append("<h%d>%s</h%d>" % (n, inline(ln[n:].strip()), n)); i += 1
        elif ln.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
            cells = lambda s: [c.strip() for c in re.split(r"(?<!\\)\|", s.strip().strip("|"))]
            rows = ["<tr>" + "".join("<th>%s</th>" % inline(c) for c in cells(ln)) + "</tr>"]
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                rows.append("<tr>" + "".join("<td>%s</td>" % inline(c.replace("\\|", "|")) for c in cells(lines[i])) + "</tr>"); i += 1
            out.append("<table>" + "".join(rows) + "</table>")
        elif re.match(r"^\s*([-*]|\d+\.)\s+", ln):
            tag = "ol" if re.match(r"^\s*\d+\.", ln) else "ul"
            items = []
            while i < len(lines) and re.match(r"^\s*([-*]|\d+\.)\s+", lines[i]):
                items.append("<li>%s</li>" % inline(re.sub(r"^\s*([-*]|\d+\.)\s+", "", lines[i]))); i += 1
            out.append("<%s>%s</%s>" % (tag, "".join(items), tag))
        elif not ln.strip():
            i += 1
        else:
            para = []
            while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", "|", "```")) and not re.match(r"^\s*([-*]|\d+\.)\s+", lines[i]):
                para.append(lines[i].strip()); i += 1
            out.append("<p>%s</p>" % inline(" ".join(para)))
    return "\n".join(out)


CSS = """
body { font-family: sans-serif; font-size: 10pt; line-height: 1.3; }
h1 { font-size: 16pt; margin-top: 0; } h2 { font-size: 12.5pt; margin-top: 12pt; } h3 { font-size: 10.5pt; margin-top: 8pt; }
p { margin: 0 0 6pt 0; text-align: left; } li { margin-bottom: 2pt; }
code { font-family: monospace; font-size: 8.5pt; }
pre { font-family: monospace; font-size: 7.6pt; background-color: #f2f2f2; padding: 4pt; margin: 0 0 6pt 0; }
table { border-collapse: collapse; margin: 0 0 8pt 0; width: 100%; }
th { background-color: #d9e2f3; font-size: 8.5pt; border: 0.5pt solid #777; padding: 2pt 3pt; text-align: left; }
td { font-size: 8.5pt; border: 0.5pt solid #777; padding: 2pt 3pt; vertical-align: top; }
"""


def main(src, dst):
    import pymupdf
    with open(src, encoding="utf-8") as fh:
        body = to_html(fh.read())
    story = pymupdf.Story(html=body, user_css=CSS)
    writer = pymupdf.DocumentWriter(dst)
    box = pymupdf.paper_rect("a4")
    where = box + (42, 42, -42, -42)
    more = True
    while more:
        dev = writer.begin_page(box)
        more, _ = story.place(where)
        story.draw(dev)
        writer.end_page()
    writer.close()
    return pymupdf.open(dst).page_count


if __name__ == "__main__":
    print("pages:", main(sys.argv[1], sys.argv[2]))
