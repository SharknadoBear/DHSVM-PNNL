"""Validate the job matrix, immutable inputs and conservative Slurm accounting."""
import hashlib
import unittest
import budget
import render

CONFIG = dict(mode="continuous", tools="tools", state="case/state", case="case",
              sha="a"*64, state_hash="b"*64, version="8.1.33",
              reference={"path":"build/reference", "hash":"3"*64},
              mpi={"path":"build/mpi", "hash":"4"*64},
              catalog="a"*16, wxor="e"*16, wsum="0"*16,
              snapshots=",".join(render.DATES))


class Launch(unittest.TestCase):
    def test_matrix(self):
        identities = set()
        jobs = []
        for p in render.RANKS:
            cases = [("reference", "STRIPED"), ("mpi", "BALANCED")]
            if p in render.TARGETS:
                cases.append(("mpi", "STRIPED"))
            for i in range(1,4):
                for variant, layout in cases:
                    t, report = render.make_job(CONFIG, variant, layout, p, i, "01:00:00")
                    self.assertNotRegex(t, "@[A-Z_]+@")
                    self.assertIn(f"ranks={p}\n", t)
                    self.assertIn(f"layout={layout}\n", t)
                    self.assertIn("--cpu-bind=cores", t)
                    self.assertIn(CONFIG[variant]["hash"], t)
                    self.assertIn(CONFIG["state_hash"], t)
                    self.assertIn(CONFIG["sha"], t)
                    self.assertEqual(hashlib.sha256(t.encode()).hexdigest(), report["script_sha256"])
                    jobs.append(report)
                    identities.add(report["input_hash"])
        self.assertEqual(len(identities), 1)
        self.assertEqual(len(jobs), 69)
        self.assertEqual(sum(j["requested_node_seconds"] for j in jobs), 105*3600)

    def test_reject_bad_jobs(self):
        for args in (("reference", "MASKED",128,1,"01:00:00"), ("mpi","STRIPED",8,1,"01:00:00"),
                     ("mpi","BALANCED",512,0,"01:00:00"), ("mpi","BALANCED",6,1,"01:00:00"),
                     ("mpi","BALANCED",2,3,"48:01:00"), ("mpi","BALANCED",1,1,"00:00:00")):
            with self.assertRaises(ValueError):
                render.make_job(CONFIG, *args)
        for change in (dict(case="../case"), dict(state="/root"),
                       dict(tools="a$(touch)"), dict(sha="c"), dict(snapshots="2013010100")):
            with self.assertRaises(ValueError):
                render.make_job(CONFIG | change, "mpi", "BALANCED", 1, 1, "48:00:00")

    def test_development_run(self):
        t, _ = render.make_job(CONFIG | dict(mode="wet", snapshots="2013033121"),
                               "reference", "STRIPED", 128, 0, "00:30:00")
        self.assertIn("mode=wet", t)

    def test_group_shim_scope_and_identity(self):
        shim = dict(group_shim_path="tools/group.so", group_shim_sha256="c"*64)
        for p in (1, 2):
            args = ("reference", "STRIPED", p, 1, "01:00:00")
            old, baseline = render.make_job(CONFIG, *args)
            script, report = render.make_job(CONFIG | shim, *args)
            self.assertNotIn("group_shim_sha256", baseline)
            self.assertNotIn("group_shim_path", baseline)
            self.assertNotIn("LD_PRELOAD", old)
            self.assertEqual(report["group_shim_sha256"], shim["group_shim_sha256"])
            self.assertEqual(report["group_shim_path"], shim["group_shim_path"])
            self.assertNotEqual(report["script_sha256"], baseline["script_sha256"])
            for key in ("binary_sha256", "input_hash"):
                self.assertEqual(report[key], baseline[key])
            self.assertIn('group_shim="$root/tools/group.so"', script)
            self.assertIn('echo "' + "c"*64 + '  $group_shim" | sha256sum --quiet -c -', script)
            self.assertIn('echo "DHSVM_GROUP_SHIM sha256=' + "c"*64 + '"', script)
            self.assertIn('bash rank.sh "$bin" "$group_shim"', script)
            self.assertEqual(script.count("LD_PRELOAD"), 1)
            self.assertIn('exec env LD_PRELOAD="$2" "$1" "$dir/run.in"', script)
        for variant, layout, p, repeat, mode in (
                ("mpi", "BALANCED", 2, 1, "continuous"), ("mpi", "STRIPED", 128, 1, "continuous"),
                ("reference", "STRIPED", 4, 1, "continuous"), ("reference", "STRIPED", 2, 1, "year"),
                ("reference", "STRIPED", 1, 0, "continuous")):
            with self.assertRaisesRegex(ValueError, "group shim"):
                render.make_job(CONFIG | shim | dict(mode=mode), variant, layout, p, repeat, "01:00:00")
        for invalid in (dict(group_shim_path="g.so"), dict(group_shim_sha256="a"*64),
                        shim | dict(group_shim_path="../g.so"), shim | dict(group_shim_path="/g.so"),
                        shim | dict(group_shim_sha256="bad")):
            with self.assertRaises(ValueError):
                render.make_job(CONFIG | invalid, *args)


class Ledger(unittest.TestCase):
    def setUp(self):
        r = dict(Account="test", ReqNodes=2, AllocNodes=2, TimelimitRaw=20, ElapsedRaw=90)
        self.rows = [dict(r, JobID="7", State="FAILED"),
                     dict(r, JobID="8", State="RUNNING"),
                     dict(r, JobID="9", State="PENDING", AllocNodes=0, ElapsedRaw=0)]
        self.ids = ["7", "8", "9"]

    def test_exact_limit(self):
        r = budget.reconcile(self.rows, self.ids, "test", 2, 2220)
        self.assertEqual(r["closed_node_seconds"], 180)
        self.assertEqual(r["open_max_node_seconds"], 4800)
        self.assertTrue(r["within_ceiling"])
        self.assertEqual(r["remaining_node_hours"], 0)
        self.assertFalse(budget.reconcile(self.rows, self.ids, "test", 2, 2221)["within_ceiling"])

    def test_incomplete(self):
        for rows in (self.rows[:2], self.rows*2, [self.rows[0] | {"Account":"typo"}]+self.rows[1:]):
            with self.assertRaises(ValueError):
                budget.reconcile(rows, self.ids, "test", 5)
        with self.assertRaises(ValueError):
            budget.reconcile(self.rows, self.ids*2, "test", 5)


if __name__ == "__main__":
    unittest.main()
