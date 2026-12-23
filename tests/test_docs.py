"""Regression tests for the documentation checker."""

from pathlib import Path
import unittest
from unittest.mock import patch

import docs


class DocumentationTests(unittest.TestCase):
    def check(self, markdown):
        tracked = b"README.md\0examples/core/app.d\0"
        with patch.object(docs.subprocess, "check_output", return_value=tracked), \
                patch.object(Path, "read_text", return_value=markdown):
            return docs.check_markdown()

    def test_explicit_examples(self):
        examples = self.check("""```d run=core
void mian() {}
```
```d
// Inside main()
auto x = 1;
```""")
        self.assertEqual(examples, [("README.md:1", "run=core", "void mian() {}")])

    def test_unknown_dependency(self):
        with self.assertRaisesRegex(SystemExit, "unknown D example"):
            self.check("```d run=mri\nvoid main() {}\n```")

    def test_imports(self):
        core = ["-Isource", "-Iviews/source"]
        mir = [*core, "-Imir/source", "-Ipackages/mir-algorithm/source"]
        profiles = docs.example_imports(mir, Path("dstan"))
        self.assertEqual(profiles["run=core"], core)
        self.assertEqual(profiles["run=mir"], mir)
        self.assertEqual(profiles["run=functional"], [*core, "-Ifunctional/source"])
        self.assertEqual(profiles["run=dstan"], [*core, f"-I{Path('dstan/source')}"])

    def test_links(self):
        program = "```d run=core\nvoid main() {}\n```\n"
        self.check(program + """# Examples
[Directory](examples/)
[Nested](examples/core "Example directory")
[Source](examples/core/app.d 'Source file')
[Heading](#examples (Section))
""")
        for link in ('[Bad](missing/ "Directory")', "[Bad](Examples/)",
                     "[Bad](missing.d 'File')", "[Bad](#missing (Section))"):
            with self.subTest(link=link), self.assertRaisesRegex(SystemExit, "broken link"):
                self.check(program + link)


if __name__ == "__main__":
    unittest.main()
