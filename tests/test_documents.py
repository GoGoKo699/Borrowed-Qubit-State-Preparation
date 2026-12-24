"""Check the local Markdown conventions used by the manuscript."""

from pathlib import Path
import re
import unittest
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parents[1]
CHAPTERS = sorted((ROOT / "paper").glob("*.md"))
PAGES = sorted(ROOT.glob("*.md")) + CHAPTERS
LINK = re.compile(r"\[[^\]\n]*\]\(([^)\n]+)\)")
INLINE = re.compile(r"\$`[^`\n]+`\$")


def headings(path):
    titles = re.findall(r"^#{1,6} (.+)$", path.read_text(encoding="utf-8"), re.M)
    return {re.sub(r"[^\w -]", "", t.lower()).replace(" ", "-") for t in titles}


class ManuscriptTests(unittest.TestCase):
    def test_local_links_and_anchors(self):
        anchors = {path: headings(path) for path in PAGES}
        for path in PAGES:
            for href in LINK.findall(path.read_text(encoding="utf-8")):
                with self.subTest(page=path.name, link=href):
                    uri = urlsplit(href)
                    if uri.scheme == "https":
                        continue
                    self.assertFalse(uri.scheme or uri.netloc)
                    target = (path.parent / unquote(uri.path)).resolve() if uri.path else path
                    self.assertTrue(target.is_relative_to(ROOT))
                    self.assertTrue(target.is_file())
                    if uri.fragment:
                        self.assertIn(unquote(uri.fragment), anchors[target])

    def test_reading_order(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertEqual(len(CHAPTERS), 17)
        for number, chapter in enumerate(CHAPTERS, start=1):
            with self.subTest(page=chapter.name):
                body = chapter.read_text(encoding="utf-8")
                self.assertTrue(body.startswith(f"# {number}. "))
                self.assertIn(f"paper/{chapter.name}", LINK.findall(readme))
                following = CHAPTERS[number].name if number < len(CHAPTERS) else "../REFERENCES.md"
                self.assertIn(following, LINK.findall(body.splitlines()[-1]))

    def test_math_delimiters(self):
        for path in PAGES:
            fence = None
            for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
                where = f"{path.name} line {number}"
                if line.startswith("```"):
                    if fence is None:
                        fence = line
                    else:
                        self.assertEqual(line, "```", where)
                        fence = None
                elif fence is None:
                    self.assertNotIn("$", INLINE.sub("", line), where)
                elif fence == "```math":
                    self.assertNotIn("$", line, where)
            self.assertIsNone(fence, path.name)
