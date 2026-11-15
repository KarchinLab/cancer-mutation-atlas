"""Checks on the web pages' search and social-share meta tags."""

from __future__ import annotations

from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlparse

import pytest

WEB_DIR = Path(__file__).resolve().parent.parent / "web"
SITE_HOST = "cancermutationatlas.org"

# Page → its expected og:url. None means the page must not set one: the locus
# browser is served from /version/<id>/, so platforms should use the shared URL.
PAGES = {
    "index.html": "https://cancermutationatlas.org",
    "studies.html": "https://cancermutationatlas.org/studies.html",
    "locus_browser.html": None,
}

REQUIRED = [
    "description",
    "og:title",
    "og:description",
    "og:type",
    "og:image",
    "og:site_name",
    "twitter:card",
    "twitter:title",
    "twitter:description",
    "twitter:image",
]

MAX_LENGTH = {
    "description": 160,
    "og:description": 124,
    "twitter:description": 160,
}


class _MetaParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.tags: dict[str, list[str]] = {}

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "meta":
            return
        a = dict(attrs)
        key = a.get("property") or a.get("name")
        if key and a.get("content") is not None:
            self.tags.setdefault(key, []).append(a["content"] or "")


def _meta(page: str) -> dict[str, list[str]]:
    parser = _MetaParser()
    parser.feed((WEB_DIR / page).read_text(encoding="utf-8"))
    return parser.tags


@pytest.fixture(scope="module", params=PAGES, ids=str)
def page(request: pytest.FixtureRequest) -> str:
    return request.param


@pytest.fixture(scope="module")
def meta(page: str) -> dict[str, list[str]]:
    return _meta(page)


@pytest.mark.parametrize("key", REQUIRED)
def test_required_tag_present_once(meta: dict[str, list[str]], key: str) -> None:
    assert len(meta.get(key, [])) == 1, f"expected exactly one {key} tag"
    assert meta[key][0].strip(), f"{key} is empty"


def test_og_url(meta: dict[str, list[str]], page: str) -> None:
    expected = PAGES[page]
    assert meta.get("og:url") == ([expected] if expected else None)


def test_content_is_single_line(meta: dict[str, list[str]]) -> None:
    # Line breaks inside an attribute value become part of the value, so an
    # editor's hard wrap shows up in previews as "aggr egated".
    for key, values in meta.items():
        for value in values:
            assert "\n" not in value, f"{key} contains a line break"
            assert "  " not in value, f"{key} contains doubled spaces"
            assert value == value.strip(), f"{key} has leading/trailing whitespace"


@pytest.mark.parametrize(("key", "limit"), MAX_LENGTH.items())
def test_length_limit(meta: dict[str, list[str]], key: str, limit: int) -> None:
    for value in meta.get(key, []):
        assert len(value) <= limit, f"{key} is {len(value)} chars (max {limit})"


@pytest.mark.parametrize("key", ["og:image", "twitter:image"])
def test_image_is_absolute_and_published(meta: dict[str, list[str]], key: str) -> None:
    for value in meta.get(key, []):
        url = urlparse(value)
        assert url.scheme == "https" and url.netloc == SITE_HOST, f"{key} must be an absolute https://{SITE_HOST} URL"
        assert url.path.startswith("/images/"), f"{key} must point under /images/"
        assert (WEB_DIR / url.path.lstrip("/")).is_file(), f"{key} file missing: web{url.path}"


def test_twitter_image_matches_og_image(meta: dict[str, list[str]]) -> None:
    assert meta.get("twitter:image") == meta.get("og:image")


def test_every_page_is_checked() -> None:
    # A new page at the site root will get shared too; list it in PAGES.
    unchecked = sorted(p.name for p in WEB_DIR.glob("*.html") if p.name not in PAGES)
    assert not unchecked, f"not in PAGES in tests/test_web_meta.py: {unchecked}"


def test_site_name_is_consistent() -> None:
    names = {page: _meta(page).get("og:site_name") for page in PAGES}
    assert len({tuple(v or ()) for v in names.values()}) == 1, names


GOOGLE_TAG_SRC = "https://www.googletagmanager.com/gtm.js?id=GTM-T5TLX3L2"


@pytest.mark.parametrize("page", sorted(PAGES))
def test_google_tag_once(page: str) -> None:
    """Each page loads the Google tag exactly once (Google's install rule)."""
    html = (WEB_DIR / page).read_text(encoding="utf-8")
    assert html.count("googletagmanager.com/") == 1
    assert f'<script async src="{GOOGLE_TAG_SRC}"></script>' in html
