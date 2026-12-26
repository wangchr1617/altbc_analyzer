"""Check both editions of the manual and reproduce the published examples offline."""

import argparse
import os
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urljoin, urlsplit

import yaml
from bs4 import BeautifulSoup
from PIL import Image

import altbc_analyzer

site = Path(os.environ.get("DOCS_SITE_DIR", "site")).resolve()
base = yaml.load(Path("mkdocs.yml").read_text(), Loader=yaml.BaseLoader)["site_url"]
EXAMPLES = {"bond_lengths": "1 6.0\n200 5.8579", "frame_hits": "67774 11483 40"}
PRIVATE = re.compile(
    r"(?i)(?:/(?:Users|home|private/tmp|tmp|scratch|mnt)/|[a-z]:[\\/]Users[\\/]"
    r"|file://|/data/home/|\.codex/|_validation/|cluster-(?:alkemie|icme)|\d+\.mu01)"
)


def check_languages(page, soup):
    # A missing route can be served at any depth. Its only safe targets are the homes.
    route = page.relative_to(site).as_posix()
    slug = "" if route == "404.html" else route.removeprefix("zh/").removesuffix("index.html")
    root = urlsplit(base).path
    expected = {"en": root + slug, "zh": root + "zh/" + slug}
    for selector, lang, path in (
        (".md-select__link[hreflang]", "hreflang", "href"),
        ("[data-locale]", "data-locale", "data-page"),
    ):
        nodes = soup.select(selector)
        actual = {node[lang]: node.get(path) for node in nodes}
        assert len(nodes) == 2 and actual == expected, (page, selector, actual, expected)


def check_links(pages):
    for page, soup in pages.items():
        for node in soup.select("a[href], img[src], script[src], link[href]"):
            href = node.get("href", node.get("src"))
            url = urlsplit(urljoin(base + page.relative_to(site).as_posix(), href))
            if url.netloc != urlsplit(base).netloc:
                continue
            root = urlsplit(base).path
            assert url.path.startswith(root), (page, href)
            target = (site / unquote(url.path[len(root) :])).resolve()
            if target.is_dir():
                target /= "index.html"
            assert target.is_relative_to(site) and target.is_file(), (page, href)
            if url.fragment:
                assert pages[target].find(id=unquote(url.fragment)), (page, href)


def check_example(slug, articles):
    script = site / "examples" / f"{slug}.py"
    assert script.read_bytes() == (Path("docs/examples") / script.name).read_bytes()
    for prefix, article in zip(("", "zh/"), articles):
        links = article.select("a[download]")
        assert len(links) == 1, slug
        url = urljoin(f"{base}{prefix}{slug}/", links[0]["href"])
        assert url == f"{base}examples/{slug}.py", url
        for block in article.select("pre code"):
            assert block.get_text().strip() in script.read_text(), slug

    # No checkout, network or previous output in the working directory.
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "examples").mkdir()
        for name in ("POSCAR", "trajectory.xyz"):
            shutil.copyfile(Path("examples") / name, work / "examples" / name)
        local = shutil.copyfile(script, work / script.name)
        result = subprocess.run(
            [sys.executable, "-I", local],
            cwd=work,
            env=dict(os.environ, MPLBACKEND="Agg"),
            check=True,
            stdout=subprocess.PIPE,
            text=True,
            timeout=180,
        )
        assert result.stdout.strip() == EXAMPLES[slug], (slug, result.stdout)
        for directory in (work, script.parent):
            with Image.open(directory / f"{slug}.png") as image:
                assert image.format == "PNG" and image.width >= 900, slug
                image.verify()


def check_site():
    for path in [Path("README.md"), *Path("docs").rglob("*"), *site.rglob("*")]:
        if path.is_file() and path.suffix in {".md", ".py", ".html", ".json", ".xml", ".css"}:
            assert not PRIVATE.search(unquote(path.read_text())), path

    pages = {p: BeautifulSoup(p.read_text(), "html.parser") for p in site.rglob("*.html")}
    routes = ["", "quickstart/", "api/", *(name + "/" for name in EXAMPLES)]
    expected = {prefix + route for prefix in ("", "zh/") for route in routes}
    assert set(pages) == {site / route / "index.html" for route in expected} | {site / "404.html"}
    sitemap = ET.parse(site / "sitemap.xml")
    assert {loc.text for loc in sitemap.iterfind(".//{*}loc")} == {base + r for r in expected}
    for page, soup in pages.items():
        check_languages(page, soup)
    check_links(pages)

    for route in routes:
        articles = []
        for lang, prefix in (("en", ""), ("zh", "zh/")):
            page = site / prefix / route / "index.html"
            soup = pages[page]
            assert soup.html["lang"] == lang and soup.article.h1, page
            source = (route or "index").rstrip("/") + (".zh.md" if prefix else ".md")
            assert (Path("docs") / source).is_file(), source
            if lang == "zh":
                assert re.search(r"[一-鿿]", soup.article.get_text()), page
            if route == "api/":
                missing = set(altbc_analyzer.__all__) - set(
                    re.findall(r"\w+", soup.article.get_text())
                )
                assert not missing, (page, missing)
            if route:
                assert soup.article.select_one(".manual-path [aria-current=page]"), page
            articles.append(soup.article)
        english, chinese = articles
        code = [[node.get_text() for node in a.select("pre code")] for a in articles]
        assert code[0] and code[0] == code[1], route
        assert len(english.select("h2")) == len(chinese.select("h2")), route
        if route.rstrip("/") in EXAMPLES:
            check_example(route.rstrip("/"), articles)
    print("Checked 10 pages, 404, localized links, anchors, API, snippets and both offline plots")


def check_browser():
    """Serve the built files at the Pages prefix without external network access."""
    from playwright.sync_api import sync_playwright

    def serve(route):
        url = urlsplit(route.request.url)
        if url.netloc != urlsplit(base).netloc:
            route.fulfill(status=204)
            return
        relative = unquote(url.path.removeprefix(urlsplit(base).path))
        path = (site / relative).resolve()
        if path.is_dir():
            path /= "index.html"
        assert path.is_relative_to(site) and path.is_file(), url
        route.fulfill(path=path)

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel="chrome")
        page = browser.new_page()
        page.route("**/*", serve)
        for lang, route in (("zh", "bond_lengths/"), ("en", "frame_hits/")):
            prefix = "zh/" if lang == "en" else ""
            target = base + ("zh/" if lang == "zh" else "") + route
            page.goto(base + prefix)
            # The instant-navigation handler needs the sitemap before intercepting clicks.
            page.wait_for_function(
                "() => performance.getEntriesByType('resource').some("
                "entry => entry.name.endsWith('/sitemap.xml'))"
            )
            # Read the retained header in the same task, before the new article arrives.
            pending = page.locator(f'article a[href$="{route}"]').first.evaluate(
                """(link, lang) => {
                    window.originalDocument = document
                    link.click()
                    const selector = '.md-select__link[hreflang="' + lang + '"]'
                    return [location.href, document.querySelector(selector).getAttribute('href')]
                }""",
                lang,
            )
            assert pending == [base + prefix + route, urlsplit(target).path], pending
            page.wait_for_selector(".manual-path")
            assert page.evaluate("window.originalDocument === document"), route
            switch = page.locator(f'.md-select__link[hreflang="{lang}"]')
            assert switch.get_attribute("href") == urlsplit(target).path
            switch.evaluate("link => link.click()")
            page.wait_for_url(target)
            assert page.locator("html").get_attribute("lang") == lang
        browser.close()
    print("Checked instant navigation and both language switches in Chrome")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--built", action="store_true", help="use existing MkDocs output")
    parser.add_argument(
        "--browser", action="store_true", help="run Playwright with installed Chrome"
    )
    args = parser.parse_args()
    if not args.built:
        subprocess.run(
            [sys.executable, "-m", "mkdocs", "build", "--strict", "-d", site], check=True
        )
    check_site()
    if args.browser:
        check_browser()
