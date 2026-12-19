"""Small offline USGS report fixtures and headless hydrograph rendering checks."""

import csv
import math
from pathlib import Path
import tempfile
import unittest

from matplotlib.backends.backend_agg import FigureCanvasAgg

import hydrographs as h


RUNS = [("reference", "PNNL"), ("tiles", "Balanced, 16 ranks")]


def report(directory):
    """Two runs with a one-day gap, one USGS estimate and a constant model."""
    with (directory / "matched_daily.csv").open("w", newline="") as daily, \
            (directory / "scores.csv").open("w", newline="") as summary:
        pairs, scores = csv.writer(daily), csv.writer(summary)
        pairs.writerow(["site_no", "run", "date", "observed_m3s", "simulated_m3s", "qualifiers"])
        scores.writerow(["site_no", "run", "days", "kge_2009", "pearson_r", "rmse_m3s"])
        for i, site in enumerate(h.SITES, 1):
            for run, _ in RUNS:
                flat = run == "tiles"
                for day, obs in [(5, 3 * i), (2, i), (4, i), (1, 3 * i)]:
                    pairs.writerow([site, run, f"2013-04-{day:02d}", obs, 2 * i if flat else obs,
                                    "A|e" if day == 4 else "A"])
                scores.writerow([site, run, 4, *(("", "", i) if flat else (1, 1, 0))])


class Hydrographs(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        report(self.path)

    def test_panels_metrics_and_gaps(self):
        fig = h.hydrographs(self.path, RUNS)
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        self.assertEqual(len(fig.axes), 9)
        text = [item.get_text() for item in fig.texts]
        self.assertEqual(text.count("Balanced, 16 ranks"), 9)
        self.assertEqual(text.count("—"), 18)
        self.assertEqual(text.count("1.000"), 18)
        self.assertIn("USGS estimate", text)
        self.assertIn("RMSE (m³/s)", text)
        for (site, (river, _)), ax in zip(h.SITES.items(), fig.axes):
            self.assertTrue(any(river in name for name in text))
            self.assertIn(f"USGS {site}", text)
            self.assertEqual(len(ax.lines), 3)
            self.assertEqual(ax.lines[0].get_markevery(), [3])
            for line in ax.lines:
                self.assertTrue(math.isnan(line.get_ydata()[2]))
        boxes = [text.get_window_extent(canvas.get_renderer()) for text in fig.texts]
        for i, box in enumerate(boxes):
            self.assertFalse(any(box.overlaps(b) for b in boxes[i + 1:]))

    def test_cli_vector_and_raster(self):
        for suffix, signature in (("pdf", b"%PDF"), ("png", b"\x89PNG"), ("svg", b"<?xml")):
            path = self.path / "figures" / ("daily." + suffix)
            h.main([str(self.path), str(path), "--run", *RUNS[0], "--run", *RUNS[1], "--dpi", "75"])
            self.assertTrue(path.read_bytes().startswith(signature))

    def test_reject_stale_or_mismatched_data(self):
        with self.assertRaisesRegex(ValueError, "Missing scores"):
            h.read_report(self.path, ["unknown"])
        with self.assertRaisesRegex(ValueError, "distinct"):
            h.hydrographs(self.path, RUNS + RUNS)
        path = self.path / "matched_daily.csv"
        original = path.read_text()
        for old, new, error in (("2013-04-02", "2013-04-01", "Duplicate date"),
                                ("2013-04-02", "2013-04-03", "Different observed"),
                                ("05,3,3,A", "05,3,4,A", "inconsistent scores"),
                                ("05,3,3,A", "05,nan,3,A", "Invalid discharge")):
            with self.subTest(change=new):
                path.write_text(original.replace(old, new, 1))
                with self.assertRaisesRegex(ValueError, error):
                    h.hydrographs(self.path, RUNS)


if __name__ == "__main__":
    unittest.main()
