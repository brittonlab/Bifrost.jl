"""T-GUARDRAIL for the links of the assembled site, without network or LaTeX."""

import contextlib
import importlib.util
import io
import subprocess
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("links", root / "docs/check-links.py")
links = importlib.util.module_from_spec(spec)
spec.loader.exec_module(links)


class PublishedLinks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.site = Path(tmp.name)
        self.pdf = Path("publications/demo/demo.pdf")
        self.page = self.site / self.pdf.parent / "index.html"
        self.page.parent.mkdir(parents=True)
        self.notebook = self.page.parent / "notebooks/hello.html"
        self.notebook.parent.mkdir()
        self.notebook.write_text("<html>Hello</html>")
        (self.site / self.pdf).write_bytes(b"demo")
        (self.site / "index.html").write_text('<h2 id="a-b">Anchor</h2>')
        self.commit = links.git("rev-parse", "HEAD").decode().strip()
        self.source = f"{links.SOURCE}/blob/{self.commit}/publications/demo/"
        self.html = ('<meta rel="pluto-cdn-root" href="assets/">'
                     f'<a href="{self.source}figures/hello.jl">Source</a>'
                     '<a href="notebooks/hello.html">rendered</a>'
                     '<a href="demo.pdf">PDF</a><iframe src="../../#a%2Db"></iframe>')

    def check(self, html, *, pdf_target="#a-b", network=None):
        self.page.write_text(html)
        uri = f"{links.posted.SITE}/v1.2/{pdf_target}"
        errors = io.StringIO()
        annotations = {uri: [1]} if pdf_target else {}
        with (patch.object(links.posted.pdf_links, "links", return_value=annotations),
              patch.object(links.posted, "network_opener", return_value=lambda _: network),
              contextlib.redirect_stderr(errors),
              contextlib.redirect_stdout(io.StringIO())):
            passed = links.check(self.site, ["v1.2.3", "v1.2"], [self.pdf])
        return passed, errors.getvalue()

    def test_required_links_and_targets(self):
        self.assertEqual(self.check(self.html), (True, ""))
        for html, missing in [
            (self.html.replace('href="demo.pdf"', ''), "missing link to demo.pdf"),
            (self.html.replace(self.commit, "old"), "expected a source link"),
            (self.html + f'<a href="{self.source}missing.jl">x</a>', "is absent"),
            (self.html + f'<a href="{self.source}figures/hello.jl#L999999">x</a>',
             "invalid line range"),
            (self.html.replace("a%2Db", "absent"), "no element with that id"),
            (self.html + '<img src="missing.svg">', "missing file"),
            (self.html + '<script src="assets/missing.js"></script>', "missing file"),
        ]:
            with self.subTest(missing=missing):
                passed, errors = self.check(html)
                self.assertFalse(passed)
                self.assertIn(missing, errors)
        self.assertFalse(self.check(self.html, pdf_target="#gone")[0])
        self.assertIn("no annotations", self.check(self.html, pdf_target="")[1])
        (self.site / self.pdf).unlink()
        self.assertIn("missing annotated PDF", self.check(self.html)[1])

    def test_notebook_links(self):
        # A working link to an index can hide a missing link to the notebook itself.
        gallery = self.notebook.parent / "index.html"
        gallery.write_text('<h2 id="demo-hello">Hello</h2>')
        indirect = self.html.replace("notebooks/hello.html", "notebooks/#demo-hello")
        self.assertIn("missing link to notebooks/hello.html", self.check(indirect)[1])
        self.assertIn("notebooks/index.html", self.check(self.html)[1])
        gallery.unlink()
        self.notebook.unlink()
        self.assertIn("notebooks/hello.html: missing file", self.check(self.html)[1])

    def test_source_links_in_a_dirty_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            def git(*args):
                subprocess.run(["git", "-C", repo, *args], check=True, capture_output=True)

            git("init", "-q")
            source = repo / "example.jl"
            source.write_text("first\n")
            git("add", "example.jl")
            git("-c", "user.name=Test", "-c", "user.email=test@example.org",
                "commit", "-qm", "fixture")
            source.write_text("first\nsecond\n")
            (repo / "new.jl").write_text("new\n")
            with patch.object(links, "ROOT", repo):
                commit = links.git("rev-parse", "HEAD").decode().strip()
                site = repo / "site"
                site.mkdir()
                for target in ("example.jl#L2", "new.jl#L1"):
                    uri = f"{links.SOURCE}/blob/{commit}/{target}"
                    (site / "index.html").write_text(f'<a href="{uri}">Source</a>')
                    with contextlib.redirect_stdout(io.StringIO()), \
                            contextlib.redirect_stderr(io.StringIO()):
                        self.assertTrue(links.check(site, ["draft"], [], working_tree=True))
                        self.assertFalse(links.check(site, ["draft"], []))

    def test_unpublished_software_doi(self):
        doi = "10.5281/zenodo.25160271"
        html = self.html + f'<a href="https://doi.org/{doi}">software</a>'
        missing = "not registered at doi.org"
        passed, warnings = self.check(html, network=missing)
        self.assertTrue(passed)
        self.assertIn("WARNING", warnings)
        self.assertFalse(self.check(html.replace(doi, doi + "0"), network=missing)[0])
        self.assertFalse(self.check(html, network="doi.org answered status 500")[0])
        self.assertEqual(self.check(html), (True, ""))

    def test_external_references(self):
        html = self.html + '<a href="https://example.org/">reference</a>'
        self.assertFalse(self.check(html, network="status 404")[0])
        passed, errors = self.check(html, network="status 403")
        self.assertTrue(passed)
        self.assertIn("unverified external reference", errors)


if __name__ == "__main__":
    unittest.main()
