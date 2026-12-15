import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import nibabel as nib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
import mefmri_deidentify as deid


class ExportTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.private = self.root / "private subject"
        self.at = self.private / "anat/unprocessed/T1w/T1w_1.nii.gz"
        self.values = np.arange(120, dtype=np.int16).reshape(4, 5, 6)
        self.affine = np.diag([1.5, 2., 3., 1.])
        self.image(self.at)

    def image(self, path, cls=nib.Nifti1Image):
        path.parent.mkdir(parents=True, exist_ok=True)
        img = cls(self.values, self.affine)
        img.header["descrip"] = b"PRIVATE"
        img.header["aux_file"] = b"PRIVATE"
        img.header.extensions.append(nib.nifti1.Nifti1Extension(6, b"PRIVATE"))
        img.header.set_slope_inter(2, 12)
        nib.save(img, path)
        path.with_name(path.name[:-7] + ".json").write_text(json.dumps({
            "EchoTime": 0.018, "PatientName": "PRIVATE",
            "PrivateMetadata": {"name": "PRIVATE"}, "SeriesDescription": "PRIVATE",
            "NORDICUsedPhase": True, "Denoising": "NORDIC",
            "NORDICSourceMagnitude": "/PRIVATE", "PhaseEncodingDirection": "j-",
        }))

    def fake_fsl(self, cmd, cwd):
        # Mimic FSL's KEEP-mask convention on a flipped voxel grid.
        image = nib.load(cwd / "input.nii.gz")
        if cmd[0] == "fslreorient2std":
            oriented = image.as_reoriented(np.array([[0, -1], [1, 1], [2, 1]]))
            nib.save(oriented, cwd / "oriented.nii.gz")
        elif cmd[0] == "fsl_deface":
            orient = nib.load(cwd / "oriented.nii.gz")
            keep = np.ones(orient.shape, dtype="u1")
            keep[-1] = 0
            nib.save(nib.Nifti1Image(keep, orient.affine), cwd / "keep.nii.gz")
            cut = np.asarray(orient.dataobj) * keep
            nib.save(nib.Nifti1Image(cut, orient.affine), cwd / "defaced.nii.gz")
        else:
            raise AssertionError(cmd)

    def test_cli_defaults_to_fsl_deface(self):
        dest = self.root / "default"
        self.addCleanup(os.umask, os.umask(0o077))
        with mock.patch.object(sys, "argv", ["deidentify", str(self.at), str(dest)]), \
                mock.patch.object(deid, "fsl", self.fake_fsl):
            deid.main()
        receipt = json.loads((dest / "deidentification.json").read_text())
        self.assertEqual(receipt["face_method"], "deface")
        self.assertEqual(receipt["backend"], "FSL fsl_deface")
        result = nib.load(dest / "anat/unprocessed/T1w/T1w_1.nii.gz")
        expected = np.array(nib.load(self.at).dataobj)
        expected[0] = 0
        np.testing.assert_array_equal(result.dataobj, expected)

    def test_subject_export(self):
        source = self.private / "func/unprocessed/PRIVATE/session_1/run_1/PRIVATE_S1_R1_E1.nii.gz"
        source.parent.mkdir(parents=True)
        source.symlink_to(self.at)
        source.with_name("PRIVATE_S1_R1_E1.json").symlink_to(self.at.with_name("T1w_1.json"))
        (source.parent / "NORDIC_DENOISING.txt").write_text("/PRIVATE")
        (self.private / "import").mkdir()
        (self.private / "import/private.log").write_text("PRIVATE")
        dest = self.root / "export"
        with mock.patch.object(deid, "fsl", self.fake_fsl):
            deid.export(self.private, dest, "deface")
        anat = nib.load(dest / "anat/unprocessed/T1w/T1w_1.nii.gz")
        expected = np.asarray(nib.load(self.at).dataobj).copy()
        expected[0] = 0
        np.testing.assert_array_equal(np.asarray(anat.dataobj), expected)
        np.testing.assert_array_equal(anat.affine, self.affine)
        func = next(dest.glob("func/**/*.nii.gz"))
        self.assertFalse(func.is_symlink())
        self.assertNotIn("PRIVATE", str(func))
        np.testing.assert_array_equal(nib.load(func).dataobj, nib.load(source).dataobj)
        self.assertEqual(nib.load(func).dataobj.slope, 2.)
        for path in dest.rglob("*"):
            if path.is_file():
                raw = gzip.open(path).read() if path.name.endswith(".gz") else path.read_bytes()
                self.assertNotIn(b"PRIVATE", raw)
        self.assertEqual(json.loads(func.with_suffix("").with_suffix(".json").read_text())["EchoTime"], 0.018)
        self.assertEqual(len(anat.header.extensions), 0)
        with self.assertRaises(ValueError):
            deid.export(self.private, dest, "deface")

    def test_scramble_preserves_support_histogram_and_transfers_only_mask(self):
        x, y, z = np.ogrid[:80, :92, :96]
        head = ((x-40)/34)**2 + ((y-46)/40)**2 + ((z-44)/42)**2 < 1
        values = np.where(head, 100 + y + z, 0).astype(np.int16)
        values[0, 0, 0] = 1  # Positive background is also protected.
        t2 = self.private / "anat/unprocessed/T2w/T2w_1.nii.gz"
        t2.parent.mkdir(parents=True)
        for path, volume in ((self.at, values), (t2, values[..., None])):
            image = nib.Nifti1Image(volume, np.eye(4))
            image.header.set_slope_inter(1.5, 0)
            nib.save(image, path)
        calls = []
        masks = []

        def fake(cmd, cwd):
            calls.append(cmd[0])
            if cmd[0] == "bet":
                img = nib.load(cwd / "head.nii.gz")
                i, j, k = np.ogrid[tuple(slice(n) for n in img.shape)]
                brain = ((2*i-40)/25)**2 + ((2*j-40)/27)**2 + ((2*k-59)/25)**2 < 1
                nib.save(nib.Nifti1Image(brain.astype("u1"), img.affine), cwd / "brain_mask.nii.gz")
            elif cmd[0] == "flirt" and "-applyxfm" in cmd:
                mask = nib.load(cwd / cmd[cmd.index("-in") + 1])
                masks.append(np.asarray(mask.dataobj) > 0)
                nib.save(mask, cwd / cmd[cmd.index("-out") + 1])
            elif cmd[0] == "flirt" and "-omat" in cmd:
                np.savetxt(cwd / "t1_to_t2.mat", np.eye(4))
            else:
                self.fail(f"Unexpected image operation: {cmd}")
        dest = self.root / "scrambled"
        with mock.patch.object(deid, "fsl", fake), mock.patch.object(deid, "fs", side_effect=AssertionError):
            deid.export(self.private, dest, "scramble")
        self.assertEqual(calls, ["bet", "flirt", "flirt"])
        for src in (self.at, t2):
            path = dest / src.relative_to(self.private)
            source, result = nib.load(src), nib.load(path)
            self.assertEqual(source.shape, result.shape)
            self.assertEqual(source.dataobj.slope, result.dataobj.slope)
            a, b = [im.dataobj.get_unscaled().squeeze() for im in (source, result)]
            self.assertTrue(np.any(a != b))
            np.testing.assert_array_equal(a[~masks[0]], b[~masks[0]])
            np.testing.assert_array_equal(a <= 1, b <= 1)
            np.testing.assert_array_equal(a == 0, b == 0)
            np.testing.assert_array_equal(np.sort(a, axis=None), np.sort(b, axis=None))
            self.assertTrue(json.loads(path.with_name(path.name[:-7]+".json").read_text())["FaceScrambled"])

    def test_failure_is_atomic(self):
        dest = self.root / "export"
        with mock.patch.object(deid, "fs", side_effect=ValueError("Missing MiDeFace")):
            with self.assertRaisesRegex(ValueError, "MiDeFace"):
                deid.export(self.at, dest, "mideface")
        self.assertFalse(dest.exists())
        self.assertFalse(list(self.root.glob(".deid-*")))
        self.assertTrue(self.at.exists())

    def test_nifti2_and_invalid_allowed_value(self):
        src, dst = self.root / "other.nii.gz", self.root / "clean.nii.gz"
        self.image(src, nib.Nifti2Image)
        deid.clean_nifti(src, dst)
        np.testing.assert_array_equal(nib.load(dst).dataobj, nib.load(src).dataobj)
        self.assertEqual(len(nib.load(dst).header.extensions), 0)
        side = src.with_name("other.json")
        side.write_text('{"SliceTiming":["PRIVATE"]}')
        with self.assertRaises(ValueError):
            deid.clean_sidecar(side)

    def test_cli_rejects_conflicting_modes(self):
        result = subprocess.run(["bash", str(ROOT / "bin/mefmri_import.sh"),
                                 str(self.at), "--face-method", "scramble"],
                                env=dict(os.environ, PIPELINE_PYTHON=sys.executable),
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--de-identify", result.stderr)


if __name__ == "__main__":
    unittest.main()
