# Lossless snapshot archive

Use Python 3.11+ and NumPy from this directory. The first `--run LABEL DIRECTORY` supplies the reference for every date. Repeat the option for **every** other run, pointing directly to the directory with `fields-*.bin`. Labels become directory names on restore. Use distinct alphanumeric labels, optionally containing underscores or hyphens. Pass the original comma-separated dates in `DHSVM_SNAPSHOTS` to catch dates absent from all runs.

```sh
python -m unittest -v test_pack
python pack.py pack "$case/input/mask.bin" snapshots.zip \
  --run reference "$ref/output" --run p1r2 "$repeat/output" --run b1r1 "$tiles/output" \
  --expect "$DHSVM_SNAPSHOTS"
python pack.py verify snapshots.zip
sha256sum snapshots.zip > snapshots.zip.sha256
```

Keep the original files until a complete verification succeeds. Keep a separate copy of the archive checksum. After transfer, check the checksum, then verify or restore selected runs.

```sh
sha256sum -c snapshots.zip.sha256
python pack.py verify snapshots.zip --run b1r1
python pack.py unpack snapshots.zip restored --run b1r1 --run reference
```

Omit `--run` on `verify` or `unpack` to process all runs. Verification reconstructs and checks every requested rank file in memory. Unpacking additionally writes `restored/mask.bin` and `restored/LABEL/fields-YYYYMMDDHH-rNNNNNN.bin`. It needs no external reference or mask. The program checks each file’s original SHA-256 before writing it. Use a new archive path or restore directory on each attempt. Interrupted operations may leave partial outputs. Progress goes to standard error once per date and run.

## Convention and size

The writer emits strictly increasing global IDs within a rank. Packing checks this order, complete active-cell coverage, finite fields, consistent dates and contiguous rank numbering. Different runs may use different rank counts. All strings used for output paths are validated or generated. No archive paths are extracted directly.

The self-contained ZIP64-compatible archive holds `mask.bin`, a JSON manifest and DEFLATE-compressed array members. The manifest records the original rank counts, per-file record counts and SHA-256 hashes in rank order. Each date has one reference map in increasing active-cell order. The other maps store the bitwise XOR of the ten little-endian uint32 field words with that reference. This preserves float32 bits, including signed zero. The ID vector concatenates ranks and stores successive uint32 differences modulo 2³² starting from zero. Both maps and ID vectors group byte positions within blocks of 32,768 rows for compression. Repeated members share a SHA-256 key.

At 4,116,905 cells, 69 runs and four dates, the original files occupy 49,995,694,320 bytes. Compressed size depends on how many bits differ. Working storage includes two maps, the mask index, cell IDs and one rank fragment. The archive covers only field snapshots and the mask. Preserve the run manifests, numerical comparisons, budgets and timing records separately.
