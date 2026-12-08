#!/usr/bin/env python3
"""Write the shared head and set navigation into every page.

The nav markup is defined once, here, and stamped into each page between the
BEGIN/END markers. That is the whole reason this script exists: on the satellite
report set the nav drifted twice because it was maintained in several files at
once. Edit NAV or HEAD, run `python3 build.py`, and all seven pages move together.

Page bodies are authored by hand in the files themselves. This script never
touches anything outside the marked blocks.
"""
import re, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))

PAGES = [
    ("index.html",      "Contents",       "vrRNA in CRISPR space"),
    ("acelake.html",    "Ace Lake",       "The Ace Lake element"),
    ("grammar.html",    "The grammar",    "The period-5 grammar"),
    ("search.html",     "The search",     "Looking for more of them"),
    ("open.html",       "Open questions", "What is not established"),
    ("candidates.html", "All 175",        "Every candidate array"),
    ("ladder.html",     "Ten arrays",     "Ten arrays as pentamer tracks"),
]

GH = "https://github.com/EvanYen121/vipr-crispr-reports/tree/main"

FONTS = (
    '<link rel="preconnect" href="https://fonts.googleapis.com">\n'
    '<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>\n'
    '<link rel="stylesheet" href="https://fonts.googleapis.com/css2?'
    'family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans+Condensed:wght@600'
    '&family=IBM+Plex+Sans:wght@400;600&display=swap">'
)


def nav(current):
    links = "".join(
        '\n  <a href="%s"%s>%s</a>' % (f, ' aria-current="page"' if f == current else "", label)
        for f, label, _ in PAGES
    )
    return (
        '<nav class="sitenav" aria-label="Pages in this set"><div class="sitenav-in">%s\n'
        '  <span class="out">'
        '<a href="%s/data" target="_blank" rel="noopener">data/</a>'
        '<a href="%s/scripts" target="_blank" rel="noopener">scripts/</a>'
        '</span>\n</div></nav>' % (links, GH, GH)
    )


def head(title):
    return (
        '<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">\n'
        '<meta name="robots" content="noindex,nofollow">\n'
        '<title>%s</title>\n%s\n'
        # nav.css first: it is the shared component, and viewer.css adapts its width
        # to this site's column. Loading it second would let it win on equal specificity.
        '<link rel="stylesheet" href="assets/nav.css?v=2">\n'
        '<link rel="stylesheet" href="assets/viewer.css?v=2">' % (title, FONTS)
    )


def stamp(text, marker, body):
    pat = re.compile(
        r"(<!-- BEGIN %s -->).*?(<!-- END %s -->)" % (marker, marker), re.S)
    if not pat.search(text):
        raise SystemExit("no %s block in this page" % marker)
    return pat.sub(lambda m: "%s\n%s\n%s" % (m.group(1), body, m.group(2)), text)


def main():
    n = 0
    for fname, _, title in PAGES:
        path = os.path.join(HERE, fname)
        if not os.path.exists(path):
            print("  skip (not written yet): %s" % fname)
            continue
        s = open(path, encoding="utf8").read()
        s = stamp(s, "HEAD", head(title))
        s = stamp(s, "NAV", nav(fname))
        open(path, "w", encoding="utf8").write(s)
        print("  stamped %s" % fname)
        n += 1
    print("%d page(s) share one nav and one head." % n)


if __name__ == "__main__":
    main()
