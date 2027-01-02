"""Build and check the ForCAD handbook using [extra.ford] in fpm.toml."""

from html.parser import HTMLParser
import json
from pathlib import Path
import posixpath
import re
import shutil
import subprocess
from urllib.parse import unquote, urlsplit

import ford


def build():
    index = Path("docs/index.md")
    text, settings = ford.load_settings(index.read_text(encoding="utf-8"))
    settings.revision = "v" + Path("VERSION").read_text().strip()
    if Path(".git").exists():
        tags = subprocess.check_output(["git", "tag", "--points-at", "HEAD"], text=True).splitlines()
        if settings.revision not in tags:
            settings.revision = "dev"

    # FORD scans directories. Restrict Studio to its entry module and public type definitions.
    public = {"forcad_studio", "forcad_studio_application", "forcad_studio_document",
              "forcad_studio_selection", "forcad_studio_viewport"}
    studio = Path("source/studio")
    settings.exclude.extend(str(p) for p in studio.rglob("*") if p.is_file() and p.stem not in public)
    settings, text = ford.parse_arguments({"project_file": index}, text, settings)
    ford.main(settings, text)
    shutil.copyfile("logo/ForCAD-horizontal.png", settings.output_dir / "media/ForCAD-horizontal.png")
    gallery = settings.output_dir / "media/studio"
    gallery.mkdir(parents=True, exist_ok=True)
    for thumbnail in Path("examples/studio/previews").glob("*.png"):
        shutil.copyfile(thumbnail, gallery / thumbnail.name)
    return settings


def module_anchors(html):
    # FORD 7 repeats argument anchors when generic interfaces share a procedure.
    seen = set()

    def first(match):
        if match[0] in seen:
            return ""
        seen.add(match[0])
        return match[0]

    return re.sub(r'<span class="anchor" id="variable-[^"]+"></span>', first, html)


def check_assistant_guides(pages, types):
    page = (pages / "assistant/roles-and-skills.md").read_text(encoding="utf-8")
    guides = {path.as_posix() for path in Path("assistant/skills").glob("*/SKILL.md")}
    linked = set(re.findall(r"assistant/skills/[^/]+/SKILL.md", page))
    if linked != guides:
        raise ValueError(f"Check the Assistant guide links: {sorted(linked ^ guides)}")
    guide = Path("assistant/skills/fortran-api/SKILL.md").read_text(encoding="utf-8")
    missing = {name for name in types if f"`{name}`" not in guide}
    if missing:
        raise ValueError(f"Missing public types in the Fortran Assistant guide: {sorted(missing)}")


def search_catalog(site, types):
    # Publish only guides and public types. Serve FORD's JavaScript with a .js extension.
    database = site / "search/search_database.json"
    script = database.read_text(encoding="utf-8")
    records = json.loads(script.partition("=")[2].strip().rstrip(";"))["pages"]
    entries = [item for item in records if item["url"].startswith("page/") or item["url"] in types]
    if not types or not types.issubset(item["url"] for item in entries):
        raise ValueError("Check the generated public type catalog and search index")
    catalog = json.dumps({"pages": entries}, ensure_ascii=False, separators=(",", ":"))
    database.with_name("catalog.js").write_text("var tipuesearch = " + catalog, encoding="utf-8")
    database.unlink()


class References(HTMLParser):
    """Collect links, anchors and public type names in one pass through the generated pages."""

    def __init__(self):
        super().__init__()
        self.anchors = {}
        self.links = []
        self.types = {}

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if anchor := values.get("id"):
            if anchor in self.anchors[self.page]:
                raise ValueError(f"{self.page}: duplicate anchor {anchor}")
            self.anchors[self.page].add(anchor)
        if tag == "img" and "alt" not in values:
            raise ValueError(f"{self.page}: add alternative text to {values.get('src')}")
        links = [values.get("href"), values.get("src")]
        if values.get("srcset"):
            links.extend(item.split()[0] for item in values["srcset"].split(",") if item.strip())
        for link in filter(None, links):
            target = urlsplit(link)
            if target.scheme or target.netloc:
                continue
            path = posixpath.join(posixpath.dirname(self.page), unquote(target.path))
            path = posixpath.normpath(path) if target.path else self.page
            self.links.append((self.page, path, unquote(target.fragment)))
            if self.page == "page/api/index.html" and "data-type" in values:
                self.types[values["data-type"]] = path

    def scan(self, site):
        for file in site.rglob("*.html"):
            self.page = file.relative_to(site).as_posix()
            self.anchors[self.page] = set()
            html = file.read_text(encoding="utf-8")
            if self.page.startswith("module/"):
                unique = module_anchors(html)
                if unique != html:
                    file.write_text(unique, encoding="utf-8")
                    html = unique
            self.feed(html)
            self.close()
            self.reset()

    def check(self, site, images):
        errors = set()
        unused = {"media/" + file.relative_to(images).as_posix() for file in images.rglob("*") if file.is_file()}
        for page, path, fragment in self.links:
            unused.discard(path)
            if path not in self.anchors and not (site / path).is_file():
                errors.add(f"{page}: missing {path}")
            elif fragment and fragment not in self.anchors.get(path, set()):
                errors.add(f"{page}: unknown section {path}#{fragment}")
        errors.update(f"Unused handbook image: {path}" for path in unused)
        if errors:
            raise ValueError("\n".join(sorted(errors)))
        print(f"Checked {len(self.links):,} local references across {len(self.anchors):,} HTML pages.")


if __name__ == "__main__":
    settings = build()
    references = References()
    references.scan(settings.output_dir)
    check_assistant_guides(settings.page_dir, references.types)
    search_catalog(settings.output_dir, set(references.types.values()))
    references.check(settings.output_dir, settings.media_dir)
