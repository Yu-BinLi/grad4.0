"""Structural input conversion checks; no physical simulation is run."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT / "tools" / "prepare_cluster_input.py"
FIXTURE = Path(__file__).parent / "data" / "2x2J2=0.5D=2conv.dat"
AXES = ("phy", "r", "l", "u", "d")


def synthetic_record(i, j, D=3, axes=AXES, dimensions=None, tokens=None):
    dimensions = dimensions or [2 if axis == "phy" else D for axis in axes]
    count = 2 * D**4
    if tokens is None:
        tokens = ["{0}.{1:05d}D-003".format(i * 10 + j, k) for k in range(count)]
    return (" ==================\n readable data\n -\n Dynamic class Tensor,data type is:\n"
            " real(kind=8)\n The rank of the Tensor is\n 5\n"
            " The number of  data of the Tensor is\n {count}\n The data of the Tensor is\n"
            " {data}\n ***   Dimension Data    ***\n sample_flag  T\n leng 5\n"
            " {dimensions}\n nameflag 1\n index Name are\n {names}\n"
            " ***   END   ***\n ***END***\n\n").format(
                count=count, data=" \t ".join(tokens), dimensions=" ".join(map(str, dimensions)),
                names="  ".join("T{0}_{1}.{2}".format(i, j, a) for a in axes))


def blocks(text):
    return [part + "***END***" for part in text.split("***END***")[:-1]]


def numeric_text(record):
    return re.search(r"The data of the Tensor is\r?\n(.*?)\*\*\*\s+Dimension Data", record, re.S).group(1)


class PrepareInputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="pbc-cu-input-")
        self.directory = Path(self.temp.name)
        self.output = self.directory / "cell4.dat"

    def tearDown(self):
        self.temp.cleanup()

    def invoke(self, source, D=3, size=4, extra=()):
        return subprocess.run([sys.executable, str(TOOL), "--source", str(source), "--D", str(D),
                               "--size", str(size), "--output", str(self.output), *extra],
                              capture_output=True, text=True)

    def source(self, text, name="2x2J2=0.5D=3conv.dat"):
        path = self.directory / name
        path.write_text(text, encoding="ascii")
        return path

    def standard(self):
        return "".join(synthetic_record(i, j) for i, j in [(2, 2), (1, 2), (2, 1), (1, 1)])

    @unittest.skipUnless(FIXTURE.is_file(), 'Requires the optional D=2 cluster-update fixture')
    def test_real_D2_is_tiled_by_labels_preserving_all_numeric_text(self):
        before = FIXTURE.read_bytes()
        result = self.invoke(FIXTURE, D=2)
        self.assertEqual(result.returncode, 0, result.stderr)
        original = {re.search(r"T\d_\d", b).group(): b for b in blocks(before.decode("ascii"))}
        output = blocks(self.output.read_bytes().decode("ascii"))
        self.assertEqual(len(output), 16)
        for index, record in enumerate(output):
            i, j = index % 4 + 1, index // 4 + 1
            expected_name = "T{0}_{1}".format(i, j)
            expected_cell = "T{0}_{1}".format((i - 1) % 2 + 1, (j - 1) % 2 + 1)
            names = re.findall(r"T\d+_\d+\.(phy|r|l|u|d)", record)
            self.assertEqual(names, list(AXES))
            self.assertEqual(re.findall(r"T\d+_\d+(?=\.)", record), [expected_name] * 5)
            self.assertEqual(numeric_text(record), numeric_text(original[expected_cell]))
        metadata = json.loads(Path(str(self.output) + ".metadata.json").read_text())
        self.assertEqual(metadata["source_D"], 2)
        self.assertEqual(metadata["target_D"], 2)
        self.assertEqual(metadata["lattice_size"], 4)
        self.assertEqual(metadata["J2_over_J1"], 0.5)
        self.assertEqual(metadata["source_sha256"], hashlib.sha256(before).hexdigest())
        self.assertEqual(metadata["output_sha256"], hashlib.sha256(self.output.read_bytes()).hexdigest())
        self.assertEqual(len(metadata["target_to_source"]), 16)
        self.assertEqual(FIXTURE.read_bytes(), before)

    def test_each_cell_keeps_its_original_axis_permutation(self):
        layouts = {(1, 1): ("r", "phy", "u", "d", "l"), (2, 1): ("d", "l", "r", "phy", "u"),
                   (1, 2): ("u", "l", "d", "r", "phy"), (2, 2): AXES}
        source = self.source("".join(synthetic_record(i, j, axes=axes) for (i, j), axes in layouts.items()))
        result = self.invoke(source)
        self.assertEqual(result.returncode, 0, result.stderr)
        for index, record in enumerate(blocks(self.output.read_text())):
            i, j = index % 4 + 1, index // 4 + 1
            cell = ((i - 1) % 2 + 1, (j - 1) % 2 + 1)
            self.assertEqual(tuple(re.findall(r"T\d+_\d+\.(phy|r|l|u|d)", record)), layouts[cell])

    def test_invalid_records_do_not_create_output(self):
        text = self.standard()
        malformed = {
            "duplicate cell": text.replace("T2_2.", "T2_1."),
            "missing cell": "".join(blocks(text)[:3]),
            "mixed names": text.replace("T2_2.r", "T1_1.r"),
            "wrong rank": text.replace("Tensor is\n 5", "Tensor is\n 4", 1),
            "complex dtype": text.replace("real(kind=8)", "complex(kind=8)", 1),
            "physical dimension": text.replace(" 2 3 3 3 3\n", " 3 3 3 3 3\n", 1),
            "virtual dimension": text.replace(" 2 3 3 3 3\n", " 2 4 3 3 3\n", 1),
            "duplicate axis": text.replace("T2_2.r", "T2_2.l", 1),
            "nonfinite": text.replace("22.00000D-003", "NaN", 1),
            "truncated data": text.replace("22.00000D-003", "", 1),
            "truncated record": text.rsplit("***END***", 1)[0],
        }
        for name, bad in malformed.items():
            with self.subTest(name=name):
                result = self.invoke(self.source(bad))
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(self.output.exists())
                self.assertFalse(Path(str(self.output) + ".metadata.json").exists())

    def test_wrong_D_wrong_coupling_and_unidentified_sources_are_refused(self):
        for name, D in [("2x2J2=0.5D=3conv.dat", 2), ("2x2J2=0.4D=3conv.dat", 3),
                        ("arbitrary.dat", 3), ("2x2J2=0.5D=3conv_tensor.dat", 3)]:
            with self.subTest(name=name, D=D):
                result = self.invoke(self.source(self.standard(), name), D=D)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(self.output.exists())

    def test_output_or_sidecar_collision_preserves_existing_bytes(self):
        source = self.source(self.standard())
        for path in [self.output, Path(str(self.output) + ".metadata.json")]:
            path.write_bytes(b"historical")
            result = self.invoke(source)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(path.read_bytes(), b"historical")
            path.unlink()

    def test_catalog_hash_mismatch_and_invalid_lattice_are_refused(self):
        source = self.source(self.standard())
        result = self.invoke(source, extra=("--source-sha256", "0" * 64))
        self.assertNotEqual(result.returncode, 0)
        for size in (2, 5):
            self.assertNotEqual(self.invoke(source, size=size).returncode, 0)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
