"""Exercise the annual receipt reader with isolated, synthetic Slurm records."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import measure as m


class Measure(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        inventory = patch.object(m, "INVENTORY", root / "all.sha256")
        inventory.start()
        self.addCleanup(inventory.stop)
        self.run_dir = root / "annual-987654"
        self.run_dir.mkdir()
        self.log = self.run_dir.with_suffix(".log")
        self.snapshots = self.run_dir / "snapshots.sha256"
        self.report = root / "run.json"
        self.script = root / "run.sbatch"

    def receipt(self, variant="reference", mode="continuous", ranks=512, shim=False):
        layout = "STRIPED" if variant == "reference" else "BALANCED"
        year = 2012 if mode == "continuous" else 2013
        state = "".join(f"{str(i)*64}  state/{name}.State.04.01.{year}.00.00.00"
                        + ("" if i == 1 else ".bin") + "\n"
                        for i, name in enumerate(("Channel", "Interception", "Snow", "Soil"), 1))
        original = ("Model Start = 04/01/2012-00\nModel End = 03/31/2013-21\n[TERRAIN]\n"
                    "Number of Model States = 1\n")
        m.INVENTORY.write_bytes((state.replace(str(year) + ".", "2012.") +
                                 m.sha(original.encode()) + "  spinup.in\n").encode())
        (self.run_dir / "state.sha256").write_bytes(state.encode())
        config = dict(mode=mode, tools="private/tools", case="secret", state="state",
                      sha=m.file_sha(m.INVENTORY), state_hash=m.sha(state.encode()),
                      version="8.1.33", catalog=m.WEIGHTS["catalog"], wxor=m.WEIGHTS["weights_xor"],
                      wsum=m.WEIGHTS["weights_sum"], snapshots=",".join(m.render.DATES))
        config[variant] = dict(path="private/build", hash="a"*64)
        if shim:
            config.update(group_shim_path="private/group.so", group_shim_sha256="b"*64)
        script, report = m.render.make_job(config, variant, layout, ranks, 1, "01:00:00")
        self.script.write_bytes(script.encode())
        self.report.write_text(json.dumps(report | dict(account="secret")))
        binary = "/private/build/model/DHSVM/sourcecode/DHSVM"
        manifest = (f"{'a'*64}  {binary}\n{config['sha']}  /secret/all.sha256\n"
                    f"{config['state_hash']}  state.sha256\n{state}")
        (self.run_dir / "manifest.txt").write_bytes(manifest.encode())
        deck = (f"Model Start = 04/01/{year}-00\nModel End = 03/31/2014-21\n[TERRAIN]\n"
                f"Decomposition = {layout}\nNumber of Model States = 0\n")
        (self.run_dir / "run.in").write_bytes(deck.encode())
        hashes = {n: m.sha((deck if n == "run.in" else n).encode()) for n in m.PRODUCTS}
        (self.run_dir / "results.sha256").write_text("".join(f"{h}  {n}\n" for n, h in hashes.items()))
        names = [f"output/fields-{date}-r{i:06d}.bin" for date in m.render.DATES for i in range(ranks)]
        self.snapshots.write_bytes("".join(f"{m.sha(n.encode())}  {n}\n" for n in names).encode())
        lo = m.CELLS // ranks
        hi = lo + int(ranks > 1)
        lines = [f"DHSVM_RUN variant={variant} layout={layout} ranks={ranks} repeat=1 mode={mode}",
                 "all.sha256: OK", binary + ": OK", "state.sha256: OK", manifest.rstrip(),
                 " libmpi_gnu.so => /opt/cray/pe/mpich/8.1.33/ofi/libmpi_gnu.so", deck.rstrip(),
                 "DHSVM_LAUNCH seconds=1003.750",
                 f"DHSVM_SNAPSHOTS_OK dates=4 ranks={ranks} cells=4116905 files={4*ranks} linked={4*(ranks-1)}",
                 f"DHSVM_FIELD_RECEIPT {m.file_sha(self.snapshots)}  snapshots.sha256",
                 f"global NumCells = 4116905, local Maximum = {hi}, local Minimum = {lo}",
                 "DHSVM_WEIGHTS " + " ".join(f"{k}={v}" for k, v in m.WEIGHTS.items()),
                 "DHSVM_INIT seconds=10",
                 f"DHSVM_WALL steps=2920 spin={400 if year==2012 else 0} seconds=420 excluded=10"]
        lines += [f"DHSVM_PHASE {key} min=10 mean=20 max=30" for key in m.PHASES]
        if shim:
            lines.append("DHSVM_GROUP_SHIM sha256=" + "b"*64)
            (self.run_dir / "run.log").write_text("".join(
                f"DHSVM_GROUP_LIFETIME rank={rank} acquired=123 released=123\n"
                for rank in reversed(range(ranks))))
        lines += ["END OF MODEL RUN", f"BUDGET {5840 if year==2012 else 2920} -42 8e10 4e10", "RUN COMPLETE"]
        self.log.write_text("\n".join(lines) + "\n")

    def extract(self, **opts):
        return m.extract(self.run_dir, self.report, **opts)

    def test_formal_continuous(self):
        self.receipt()
        row = self.extract(script=self.script)
        self.assertEqual((row["seconds"], row["vertical_mean_s"], row["steps"]), (420, 20, 2920))
        self.assertEqual((row["bulk_files_verified"], row["script_verified"]), (0, 1))
        self.assertEqual(row["budget_rows"], 5840)
        self.assertEqual(row["group_shim_sha256"], "")
        self.assertNotIn("valid", row)
        for text in ("secret", "private", "987654", "account"):
            self.assertNotIn(text, str(row))

    def test_year_and_single_rank(self):
        self.receipt(variant="mpi", mode="year", ranks=1)
        row = self.extract()
        self.assertEqual((row["local_min"], row["local_max"], row["snapshot_files"]), (m.CELLS, m.CELLS, 4))
        self.assertEqual((row["spin_s"], row["budget_rows"], row["script_verified"]), (0, 2920, 0))

    def test_group_shim_integrity(self):
        for p in (1, 2):
            self.receipt(ranks=p, shim=True)
            row = self.extract(script=self.script)
            self.assertEqual(row["group_shim_sha256"], "b"*64)
            self.assertNotIn("group_shim_path", row)
            self.assertNotIn("private", str(row))
        with self.assertRaisesRegex(ValueError, "submitted script"):
            self.extract()
        meta = json.loads(self.report.read_text())
        for key, value in (("group_shim_path", "other.so"), ("group_shim_sha256", "a"*64)):
            self.report.write_text(json.dumps(meta | {key: value}))
            with self.assertRaises(ValueError):
                self.extract(script=self.script)
        self.report.write_text(json.dumps(meta))
        log = self.log.read_text()
        receipt = m.one(log.splitlines(), "DHSVM_GROUP_SHIM")
        for bad in ("", receipt + "\n" + receipt, receipt.replace("b"*64, "d"*64)):
            self.log.write_text(log.replace(receipt, bad))
            with self.assertRaisesRegex(ValueError, "group shim digest"):
                self.extract(script=self.script)

    def test_group_shim_active_on_each_rank(self):
        self.receipt(ranks=2, shim=True)
        raw = self.run_dir / "run.log"
        original = raw.read_text()
        for bad in ("", original*2, original.replace("rank=1", "rank=0"),
                    original.replace("rank=1", "rank=2"), original.replace("123", "0"),
                    original.replace("released=123", "released=122"), original + "DHSVM_GROUP_LIFETIME\n"):
            raw.write_text(bad)
            with self.assertRaisesRegex(ValueError, "group lifetime"):
                self.extract(script=self.script)
        raw.unlink()
        with self.assertRaisesRegex(ValueError, "requires run.log"):
            self.extract(script=self.script)
        self.receipt(ranks=2)
        raw.write_text(original)
        with self.assertRaisesRegex(ValueError, "unexpected group lifetime"):
            self.extract(script=self.script)

    def test_incomplete_or_altered_log(self):
        self.receipt()
        original = self.log.read_text()
        for old, new in (("repeat=1", "repeat=0"), ("mode=continuous", "mode=wet"),
                         ("steps=2920", "steps=120"), ("spin=400", "spin=0"), ("dates=4", "dates=6"),
                         ("linked=2044", "linked=0"), ("Minimum = 8040", "Minimum = 0"),
                         ("seconds=420", "seconds=nan"), ("seconds=1003.750", "seconds=-1"),
                         ("weights_xor=46", "weights_xor=45"), ("stations=885", "stations=884"),
                         ("mean=20", "mean=31"), ("mean=20", "mean=nan"),
                         ("DHSVM_PHASE output", "DHSVM_PHASE channel"),
                         ("BUDGET 5840", "BUDGET 2920"), ("8e10", "inf"),
                         ("8.1.33", "8.1.30"), ("state.sha256: OK", "state.sha256: FAILED"),
                         ("END OF MODEL RUN", ""), ("RUN COMPLETE", ""),
                         ("DHSVM_INIT seconds=10", "DHSVM_INIT seconds=10\nDHSVM_INIT seconds=10")):
            with self.subTest(old=old, new=new):
                self.assertIn(old, original)
                self.log.write_text(original.replace(old, new))
                with self.assertRaises(ValueError):
                    self.extract()

    def test_renderer_consistency(self):
        self.receipt()
        original = json.loads(self.report.read_text())
        for key, value in dict(ranks=128, variant="mpi", layout="BALANCED", repeat=2, mode="year",
                               nodes=3, input_hash="0"*64, binary_sha256="1"*64, script_sha256="2"*64,
                               requested_node_seconds=4*7200).items():
            with self.subTest(key=key):
                self.report.write_text(json.dumps(original | {key: value}))
                with self.assertRaises(ValueError):
                    self.extract(script=self.script)

    def test_inventory_verification(self):
        for name in ("state.sha256", "manifest.txt", "run.in", "results.sha256"):
            with self.subTest(name=name):
                self.receipt()
                path = self.run_dir / name
                path.write_bytes(path.read_bytes()[1:])
                with self.assertRaises(ValueError):
                    self.extract()
        self.receipt()
        deck = self.run_dir / "run.in"
        old = m.file_sha(deck)
        deck.write_bytes(deck.read_bytes() + b"Unapproved change = 1\n")
        receipts = self.run_dir / "results.sha256"
        receipts.write_text(receipts.read_text().replace(old, m.file_sha(deck)))
        with self.assertRaisesRegex(ValueError, "deck differs"):
            self.extract()

    def test_separate_spinup_inventory(self):
        self.receipt()
        path = self.run_dir / "lead.sha256"
        seed = (self.run_dir / "state.sha256").read_bytes().replace(b"state/", b"output/")
        path.write_bytes(seed)
        self.assertEqual(self.extract(seed_inventory=path)["steps"], 2920)
        path.write_bytes(seed.replace(b"1"*64, b"a"*64))
        with self.assertRaisesRegex(ValueError, "selected lead-in"):
            self.extract(seed_inventory=path)
        self.receipt(mode="year")
        with self.assertRaisesRegex(ValueError, "requires continuous"):
            self.extract(seed_inventory=path)

    def test_verify_bulk_when_staged(self):
        self.receipt()
        with self.assertRaises(FileNotFoundError):
            self.extract(require_outputs=True)
        (self.run_dir / "output").mkdir()
        for count, name in enumerate(list(m.PRODUCTS)[1:], 1):
            path = self.run_dir / name
            path.write_bytes(name.encode())
            self.assertEqual(self.extract()["bulk_files_verified"], count)
        self.assertEqual(self.extract(require_outputs=True)["bulk_files_verified"], 3)
        path.write_bytes(b"not the original output")
        with self.assertRaisesRegex(ValueError, "digest"):
            self.extract()

    def test_snapshot_receipt_required_and_legacy(self):
        self.receipt(ranks=2)
        current = self.extract()
        log = self.log.read_text()
        receipt = m.one(log.splitlines(), "DHSVM_FIELD_RECEIPT")
        self.log.write_text(log + receipt + "\n")
        with self.assertRaisesRegex(ValueError, "exactly one"):
            self.extract()
        self.log.write_text(log.replace(receipt, ""))
        with self.assertRaisesRegex(ValueError, "DHSVM_FIELD_RECEIPT"):
            self.extract()
        self.snapshots.unlink()
        self.assertEqual(self.extract(), current)
        with self.assertRaisesRegex(ValueError, "missing snapshots"):
            self.extract(script=self.script)
        self.log.write_text(log)
        with self.assertRaisesRegex(ValueError, "missing snapshots"):
            self.extract()

    def test_snapshot_inventory(self):
        self.receipt(ranks=2)
        original = self.snapshots.read_bytes()
        self.snapshots.write_bytes(original[:-1])
        with self.assertRaisesRegex(ValueError, "digest"):
            self.extract()
        lines = original.splitlines(keepends=True)
        log = self.log.read_text()
        for invalid in (lines[:-1], lines + lines[:1], lines[::-1],
                        [lines[0].replace(b"r000000", b"r000002"), *lines[1:]],
                        [lines[0].replace(m.render.DATES[0].encode(), b"2013040100"), *lines[1:]]):
            self.snapshots.write_bytes(b"".join(invalid))
            self.log.write_text(log.replace(m.sha(original), m.file_sha(self.snapshots)))
            with self.assertRaises(ValueError):
                self.extract()

    def test_snapshot_files_when_staged(self):
        self.receipt(ranks=2)
        (self.run_dir / "output").mkdir()
        for name in m.inventory(self.snapshots.read_text()):
            path = self.run_dir / name
            path.write_bytes(name.encode())
        self.assertEqual(self.extract(script=self.script)["snapshot_files"], 8)
        path.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "wrong digest"):
            self.extract()
        path.unlink()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            self.extract()


if __name__ == "__main__":
    unittest.main()
