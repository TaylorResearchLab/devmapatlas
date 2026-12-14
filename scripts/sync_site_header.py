"""Apply or check the shared static header on top-level GitHub Pages HTML."""
from argparse import ArgumentParser
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
HEADER_RE = re.compile(r"<header\b[^>]*>.*?</header>", re.S)
BODY_RE = re.compile(r"<body\b[^>]*>", re.I)
STYLESHEET = '<link rel="stylesheet" href="./assets/site-header.css">'
NAV = (
    ("./communities.html", "Communities"),
    ("./datasets.html", "Datasets"),
    ("./features.html", "Explore Features"),
    ("./index.html#gene-search", "Find a gene"),
    ("./index.html#resources", "Resources"),
    ("./index.html#contribute", "Contribute"),
)


def header(page):
    home = " site-header--home" if page == "index.html" else ""
    links = []
    for href, label in NAV:
        current = ' aria-current="page"' if href == f"./{page}" else ""
        links.append(f'<a href="{href}"{current}>{label}</a>')
    return (
        f'<header class="site-header{home}"><div class="site-header__inner">\n'
        '<a class="site-header__brand" href="./" aria-label="DevMap home">'
        '<img class="site-header__logo" src="./assets/devmap.png" alt="" width="80" height="80">'
        '<span>Dev<span class="site-header__accent">Map</span></span></a>\n'
        '<nav class="site-header__nav" aria-label="Main navigation">'
        + "".join(links)
        + "</nav>\n</div></header>"
    )


def sync(docs, check=False):
    if not all((docs / "assets" / f).is_file() for f in ("site-header.css", "devmap.png")):
        raise ValueError("The published header stylesheet and logo must exist in assets/")
    pages = sorted(docs.glob("*.html"))
    if not pages:
        raise ValueError(f"No HTML pages in {docs}")
    changed = []
    for page in pages:
        original = page.read_text(encoding="utf-8")
        if len(HEADER_RE.findall(original)) != 1:
            raise ValueError(f"Expected one header in {page.name}")
        updated = HEADER_RE.sub(lambda _: header(page.name), original)
        if STYLESHEET not in updated:
            if "</head>" in updated:
                updated = updated.replace("</head>", STYLESHEET + "\n</head>", 1)
            else:
                # Older pages omit the head wrapper, but explicitly start the body.
                updated, n = BODY_RE.subn(lambda m: STYLESHEET + "\n" + m[0], updated, count=1)
                if not n:
                    updated = updated.replace('<header class="site-header', STYLESHEET + '\n<header class="site-header', 1)
        if updated != original:
            changed.append(page.name)
            if not check:
                page.write_text(updated, encoding="utf-8")
    return len(pages), changed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--docs", type=Path, default=ROOT / "docs")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    total, changed = sync(args.docs, args.check)
    print(f"{total} pages checked; {len(changed)} {'out of sync' if args.check else 'updated'}")
    if args.check and changed:
        print(", ".join(changed), file=sys.stderr)
    return int(args.check and bool(changed))


if __name__ == "__main__":
    sys.exit(main())
