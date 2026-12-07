"""Check the local pkgdown site, its fragment links and its rendered TeX."""
import argparse
import json
import re
import subprocess
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Document(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids = set()
        self.links = set()
        self.text = []
        self.skip = 0
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        key = {"a": "href", "img": "src", "script": "src", "link": "href"}.get(tag)
        if key and attrs.get(key):
            self.links.add(attrs[key])
        if tag in ("script", "style", "pre", "code"):
            self.skip += 1

    def handle_endtag(self, tag):
        if tag in ("script", "style", "pre", "code"):
            self.skip -= 1

    def handle_data(self, text):
        if not self.skip:
            self.text.append(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site", type=Path)
    parser.add_argument("katex", type=Path, help="Path to R's bundled katex.js")
    args = parser.parse_args()
    root = args.site.resolve()
    docs = {path: Document(path) for path in root.rglob("*.html")}
    if not docs:
        raise SystemExit("No HTML pages found")
    failures = []
    equations = []
    for path, document in docs.items():
        page = str(path.relative_to(root))
        for href in sorted(document.links):
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            target = unquote(url.path)
            dest = root / target[1:] if target.startswith("/") else path.parent / target
            dest = dest.resolve() if target else path
            if dest.is_dir():
                dest /= "index.html"
            if not dest.exists():
                failures.append((page, href, "missing file"))
            elif url.fragment and dest in docs and unquote(url.fragment) not in docs[dest].ids:
                failures.append((page, href, "missing fragment"))
        for match in re.finditer(r"\\\((.*?)\\\)|\\\[(.*?)\\\]", "".join(document.text), re.S):
            equations.append({"page": page, "tex": match.group(1) or match.group(2)})
    print(f"{len(docs)} HTML pages, {len(failures)} unresolved local links")
    for failure in failures:
        print(*failure)
    # Use R's own standalone KaTeX engine. This supplements the package check
    # on hosts without the optional R V8 package or a working browser display.
    command = """
const katex = require(process.argv[1]);
const equations = JSON.parse(require('fs').readFileSync(0, 'utf8'));
for (const eq of equations) {
  try {
    katex.renderToString(eq.tex, {throwOnError: true, output: 'mathml', strict: 'ignore'});
  } catch (err) {
    console.error(eq.page, eq.tex, err.message);
    process.exitCode = 1;
  }
}
console.log(equations.length, 'equations checked with KaTeX', katex.version);
"""
    subprocess.run(["node", "-e", command, str(args.katex.resolve())],
                   input=json.dumps(equations), text=True, check=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
