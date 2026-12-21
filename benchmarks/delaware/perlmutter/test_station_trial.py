"""Check the separate station experiment without requiring Perlmutter."""
import unittest

import station_trial


class StationTrialTest(unittest.TestCase):
    def test_render(self):
        job = station_trial.render("build", "case", "profile", ".", "8.1.33")
        self.assertIn("for spec in sparse-1 dense-1 dense-2 sparse-2;", job)
        self.assertIn("ranks=128\n", job)
        self.assertIn("layout=STRIPED\n", job)
        self.assertIn('original="$root/profile/mpi-STRIPED"', job)
        self.assertIn("cmp snapshots.sha256", job)
        self.assertIn("cmp results.sha256", job)
        self.assertIn("cmp <(grep '^DHSVM_WEIGHTS '", job)
        self.assertIn("--wrap=InitInterpolationWeights", job)
        self.assertNotRegex(job, r"@[A-Z]+@")

    def test_names(self):
        for unsafe in ("..", "../outside", "a b", "$(command)", "bad\nname"):
            with self.subTest(unsafe=unsafe), self.assertRaises(ValueError):
                station_trial.render("build", "case", unsafe, ".", "8.1.33")


if __name__ == "__main__":
    unittest.main()
