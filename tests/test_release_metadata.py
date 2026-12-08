"""Keep the source version and public installation instructions consistent."""

from pathlib import Path
import re
import tomllib

import pedro


def test_source_citation_and_published_install_tag():
    root = Path(__file__).resolve().parents[1]
    version = pedro.__version__
    citation = (root / "CITATION.cff").read_text(encoding="utf-8")
    assert re.search(r'^version: "([^"]+)"$', citation, re.M).group(1) == version
    published = version
    if ".dev" in version:
        changelog = (root / "CHANGELOG.md").read_text(encoding="utf-8")
        published = re.search(r"^## (\d+\.\d+\.\d+(?:(?:a|b|rc)\d+)?) \(", changelog, re.M).group(1)
    for instructions in ("README.md", "docs/installation.md"):
        assert f"https://github.com/Fisicas/PEDRO@v{published}" in (root / instructions).read_text(encoding="utf-8")
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    assert "Development Status :: 4 - Beta" in project["project"]["classifiers"]
    assert "ONIOM" in project["project"]["description"]
