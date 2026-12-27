import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from mimicneoai.__main__ import main
from mimicneoai.functions.epitope_tiering import get_gene_expression


class TestRsem(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.target = self.root / "out" / "S1"
        for name in ("r1.fq", "r2.fq", "Genome", "ref.grp"):
            (self.root / name).touch()
        self.args = ["rsem", "-s", "S1", "-1", str(self.root / "r1.fq"),
                     "-2", str(self.root / "r2.fq"), "--reference", str(self.root / "ref"),
                     "-o", str(self.root / "out")]

    def simulate(self, cmd, check):
        self.assertTrue(check)
        if cmd[0] == "fastp":
            for flag in ("-o", "-O"):
                Path(cmd[cmd.index(flag) + 1]).touch()
        elif cmd[0] == "STAR":
            self.assertEqual(cmd[cmd.index("--quantMode") + 1], "TranscriptomeSAM")
            self.assertTrue(all(Path(path).is_file() for path in cmd[-2:]))
            work = Path(cmd[cmd.index("--outFileNamePrefix") + 1])
            (work / "Aligned.toTranscriptome.out.bam").touch()
            (work / "Log.final.out").touch()
        else:
            self.assertEqual(cmd[0], "rsem-calculate-expression")
            self.assertIn("--paired-end", cmd)
            self.assertIn("--alignments", cmd)
            self.assertTrue(Path(cmd[-3]).is_file())
            self.assertEqual(Path(cmd[-2]), self.root / "ref")
            Path(f"{cmd[-1]}.genes.results").write_text("gene_id\tTPM\ngeneA.1\t12.5\n")

    @patch("mimicneoai.plugins.rsem.shutil.which", return_value="installed")
    def test_output_for_tiering(self, which):
        with patch("subprocess.run", side_effect=self.simulate) as execute, redirect_stdout(StringIO()):
            self.assertEqual(main(self.args), 0)
        cmds = [call.args[0] for call in execute.call_args_list]
        self.assertEqual([cmd[0] for cmd in cmds], ["fastp", "STAR", "rsem-calculate-expression"])
        self.assertEqual(cmds[1][cmds[1].index("--genomeDir") + 1], self.root)
        self.assertEqual(cmds[2][cmds[2].index("--strandedness") + 1], "reverse")
        genes = get_gene_expression(self.target / "S1.genes.results")
        self.assertEqual(genes.to_dict(), {"geneA": 12.5})
        self.assertEqual(list(self.target.parent.iterdir()), [self.target])

    def test_existing_results_are_preserved(self):
        self.target.mkdir(parents=True)
        genes = self.target / "S1.genes.results"
        genes.write_text("previous run")
        with patch("subprocess.run") as execute, redirect_stderr(StringIO()), self.assertRaises(SystemExit):
            main(self.args)
        execute.assert_not_called()
        self.assertEqual(genes.read_text(), "previous run")

    def test_missing_tool(self):
        with patch("mimicneoai.plugins.rsem.shutil.which", return_value=None), redirect_stderr(StringIO()) as err:
            with self.assertRaises(SystemExit):
                main(self.args)
        self.assertIn("fastp not found", err.getvalue())
        self.assertFalse(self.target.exists())

    @patch("mimicneoai.plugins.rsem.shutil.which", return_value="installed")
    def test_failed_alignment_stops_quantification(self, which):
        failure = subprocess.CalledProcessError(2, ["STAR"])
        with patch("subprocess.run", side_effect=[None, failure]) as execute, redirect_stderr(StringIO()) as err:
            with self.assertRaises(SystemExit) as exc:
                main(self.args)
        self.assertEqual(exc.exception.code, 1)
        self.assertIn("STAR failed", err.getvalue())
        self.assertEqual(execute.call_count, 2)
        self.assertEqual(list(self.target.parent.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
