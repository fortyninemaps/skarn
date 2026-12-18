"""Build the static Skarn manual with Python 3.10+, markdown-it-py and KaTeX."""

import json
import re
import subprocess
from html import escape
from pathlib import Path
from shutil import copyfile, copytree, which
from urllib.parse import urljoin, urlsplit

try:
    from markdown_it import MarkdownIt
except ModuleNotFoundError as error:
    if error.name != "markdown_it":
        raise
    raise SystemExit("Install the documentation dependency with python3 -m pip install 'markdown-it-py>=3,<5'")

DOCS = Path(__file__).resolve().parent
SITE = DOCS / "site"
KATEX = DOCS / "node_modules" / "katex"
REPOSITORY = "https://github.com/fortyninemaps/skarn"
CHAPTERS = {
    "api": "API",
    "algorithms": "Algorithms",
    "precision": "Precision",
    "math": "Mathematics",
}


def site_link(href):
    """Keep chapter links local and point outside the manual to the repository."""
    url = urlsplit(href)
    if url.scheme or url.netloc or not url.path:
        return href
    if url.path.startswith("../"):
        return urljoin(f"{REPOSITORY}/blob/main/docs/", href)
    if url.path.endswith(".md"):
        return url._replace(path=url.path[:-3] + ".html").geturl()
    return href


def heading_id(title, used):
    # Follow the fragment names used in the Markdown, including repeated examples.
    base = re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-") or "section"
    slug = base
    n = 1
    while slug in used:
        slug = f"{base}-{n}"
        n += 1
    used.add(slug)
    return slug


def chapter_contents(tokens):
    """Find the guide's introductory list or table of section links."""
    for i, token in enumerate(tokens):
        if token.type == "heading_open" and token.tag == "h2":
            break
        if token.level == 0 and token.type in ("bullet_list_open", "table_open"):
            for j in range(i + 1, len(tokens)):
                if tokens[j].level == 0:
                    break
            links = [
                child.attrGet("href")
                for t in tokens[i:j]
                for child in t.children or []
                if child.type == "link_open"
            ]
            if links and all(href.startswith("#") for href in links):
                return i, j + 1
    return None


def signature(tokens, idx, options, env):
    # Prefer breaking at an argument boundary to splitting an identifier.
    code = escape(tokens[idx].content).replace("(", "(<wbr>")
    return f"<code>{code}</code>"


def inline_math(state, silent):
    """Read $...$ before Markdown can interpret TeX escapes or subscripts."""
    if state.src[state.pos] != "$":
        return False
    start = state.pos + 1
    end = state.src.find("$", start, state.posMax)
    while end > start and state.src[end - 1] == "\\":
        end = state.src.find("$", end + 1, state.posMax)
    if end <= start or state.src[start].isspace() or state.src[end - 1].isspace():
        return False
    if not silent:
        state.push("math_inline", "math", 0).content = state.src[start:end]
    state.pos = end + 1
    return True


def render_math(path, tokens):
    """Typeset a chapter in one Node process. Only KaTeX output becomes HTML."""
    equations = []
    for token in tokens:
        if token.type == "fence" and token.info.strip() == "math":
            equations.append((token, True))
        elif token.type == "inline":
            for child in token.children:
                if child.type == "math_inline":
                    equations.append((child, False))
    if not equations:
        return
    result = subprocess.run(
        ["node", "render-math.cjs"],
        cwd=DOCS,
        input=json.dumps([(t.content, display) for t, display in equations]),
        capture_output=True,
        encoding="utf-8",
    )
    if result.returncode:
        raise SystemExit(f"{path.name}: {result.stderr.strip()}")
    for (token, display), html in zip(equations, json.loads(result.stdout), strict=True):
        if display:
            token.type = "html_block"
            token.content = f'<div class="equation" tabindex="0">{html}</div>\n'
        else:
            token.type = "html_inline"
            token.content = html


def chapter(path):
    md = MarkdownIt("commonmark", {"html": False}).enable("table")
    md.inline.ruler.before("escape", "math_inline", inline_math)
    tokens = md.parse(path.read_text(encoding="utf-8"))
    title = path.stem.capitalize()
    used = {"top"}
    for i, token in enumerate(tokens):
        if token.type == "heading_open":
            text = "".join(t.content for t in tokens[i + 1].children)
            token.attrSet("id", heading_id(text, used))
            if token.tag == "h1":
                title = text
        elif token.type == "table_open":
            labels = []
        elif token.type == "th_open":
            labels.append("".join(t.content for t in tokens[i + 1].children))
        elif token.type == "tr_open":
            column = 0
        elif token.type == "td_open":
            # The compact layout repeats column labels beside each value.
            token.attrSet("data-label", labels[column])
            column += 1
        elif token.type == "inline":
            for child in token.children:
                if child.type == "link_open":
                    child.attrSet("href", site_link(child.attrGet("href")))

    render_math(path, tokens)
    # Keep wide tables and preformatted examples scrollable by keyboard.
    md.renderer.rules["table_open"] = lambda *_: '<div class="scroll" tabindex="0"><table>\n'
    md.renderer.rules["table_close"] = lambda *_: '</table></div>\n'
    if path.stem == "api":
        md.renderer.rules["code_inline"] = signature

    def render(part):
        html = md.renderer.render(part, md.options, {})
        return html.replace("<pre>", '<pre tabindex="0">')

    contents = chapter_contents(tokens)
    if not contents:
        return title, render(tokens)
    start, end = contents
    return title, f"""<div class="intro">
{render(tokens[:start])}</div>
<nav class="contents" aria-label="On this page">
<div class="label">On this page</div>
{render(tokens[start:end])}<a href="#top">Back to top ↑</a>
</nav>
<div class="body">
{render(tokens[end:])}</div>
"""


def page(path, navigation):
    title, body = chapter(path)
    links = []
    for stem, label in navigation.items():
        current = ' aria-current="page"' if stem == path.stem else ""
        links.append(f'<a href="{escape(stem)}.html"{current}>{escape(label)}</a>')

    layout = "cover" if path.stem == "index" else "chapter"
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{escape(title)} · Skarn documentation</title>
  <link rel="stylesheet" href="katex/katex.min.css">
  <link rel="stylesheet" href="style.css">
</head>
<body id="top">
  <header>
    <a class="brand" href="index.html">Skarn <span class="label">Documentation</span></a>
    <nav aria-label="Chapters">{' '.join(links)}</nav>
  </header>
  <main class="{layout}" data-page="{escape(path.stem)}">
    <article>
{body}    </article>
  </main>
  <footer>
    <a href="index.html">Contents</a>
    <a href="#top">Back to top ↑</a>
    <a href="{REPOSITORY}">Skarn on GitHub ↗</a>
  </footer>
</body>
</html>
"""


def build():
    if not which("node") or not KATEX.is_dir():
        raise SystemExit("Install Node.js and run 'npm ci --prefix docs' from the repository root.")
    sources = {p.stem: p for p in sorted(DOCS.glob("*.md")) if p.is_file()}
    navigation = {s: label for s, label in CHAPTERS.items() if s in sources}
    for stem in sources:
        if stem != "index":
            navigation.setdefault(stem, stem.capitalize())
    assets = SITE / "katex"
    assets.mkdir(parents=True, exist_ok=True)
    copyfile(KATEX / "LICENSE", assets / "LICENSE")
    copyfile(KATEX / "dist/katex.min.css", assets / "katex.min.css")
    copytree(KATEX / "dist/fonts", assets / "fonts", dirs_exist_ok=True)
    for asset in (DOCS / "style.css", *DOCS.glob("*.svg")):
        copyfile(asset, SITE / asset.name)
    for path in sources.values():
        output = SITE / path.with_suffix(".html").name
        output.write_text(page(path, navigation), encoding="utf-8")
    print(f"Built {len(sources)} pages in {SITE}")


if __name__ == "__main__":
    build()
