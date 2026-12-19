"""Plot checks using the synthetic fixtures in test_scaling only."""
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

import plot_scaling as plot
from test_scaling import fixture, report, s


def analysis(rows, omitted=None):
    return json.loads(json.dumps(report(rows, omitted), default=float))


class TestPlotScaling(unittest.TestCase):
    def test_cli_and_bad_evidence(self):
        data = analysis(fixture())
        with tempfile.TemporaryDirectory() as tmp:
            src, dst = Path(tmp) / "result.json", Path(tmp) / "scaling.png"
            src.write_text(json.dumps(data), encoding="utf-8")
            self.assertEqual(plot.main([str(src), str(dst)]), 0)
            self.assertTrue(dst.read_bytes().startswith(b"\x89PNG"))
            bad = Path(tmp) / "bad.png"
            for fields in (dict(groups=data["groups"][:-1]), dict(valid_runs=0),
                           dict(status="PARTIAL"), dict(comparisons=[]),
                           dict(groups=[*data["groups"], data["groups"][0]])):
                src.write_text(json.dumps({**data, **fields}), encoding="utf-8")
                with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as exc:
                    plot.main([str(src), str(bad)])
                self.assertEqual(exc.exception.code, 2)
                self.assertFalse(bad.exists())

    def test_fail_and_exclusions(self):
        omitted = {128: "empty rank", 512: "empty rank"}
        rows = fixture(omitted)
        for i in s.REPEATS:
            rows[(*s.MASKED, 256, i)][5] = 1500 / 256
        data = analysis(rows, omitted)
        self.assertEqual(data["status"], "FAIL")
        plot.validate(data)
        target = plot.figure(data).axes[-1]
        self.assertAlmostEqual(target.patches[0].get_height(), 20.)
        self.assertAlmostEqual(target.patches[1].get_height(), -100 / 15)
        self.assertIn("MASKED", target.get_xticklabels()[1].get_text())
        data["comparisons"][1]["median_time_reduction"] = 0.5
        with self.assertRaisesRegex(ValueError, "median_time_reduction"):
            plot.validate(data)


if __name__ == "__main__":
    unittest.main()
