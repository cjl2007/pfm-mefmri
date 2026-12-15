"""Export reviewed kinds of imported images into a separate, coded subject tree."""
import argparse
import ctypes
import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import nibabel as nib
from nibabel.orientations import io_orientation, ornt_transform
from nibabel.processing import resample_from_to, resample_to_output
from scipy.ndimage import binary_closing, distance_transform_edt, gaussian_filter, label
import numpy as np


NUMERIC = set("""EchoTime EchoTime1 EchoTime2 EchoNumber RepetitionTime
    EffectiveEchoSpacing TotalReadoutTime FlipAngle InversionTime MagneticFieldStrength
    MultibandAccelerationFactor ParallelReductionFactorInPlane ReconMatrixPE
    AcquisitionMatrixPE BandwidthPerPixelPhaseEncode DwellTime PartialFourier
    NumberOfVolumesDiscardedByScanner NumberOfVolumesDiscardedByUser
    NORDICNoiseVolumeLast NORDICTrailingNoRFVolumesPresentInSource
    NORDICTrailingNoRFVolumesExcised PipelineTrailingNoRFVolumesExcised
    PipelineTrailingNoRFVolumeStart""".split())
BOOLEAN = {"NORDICUsedMagnitude", "NORDICUsedPhase", "NORDICNoRFVolumesUsed"}
DIRECTIONS = {"i", "i-", "j", "j-", "k", "k-"}
STANDARD_TASKS = {"rest", "motor", "effort", "ereg", "language", "nback"}
ANAT_NAME = re.compile(r"(T[12]w)_([1-9][0-9]*)\.nii\.gz")
RUN_IMAGE = re.compile(r"(.+)_S([0-9]+)_R([0-9]+)_E([0-9]+)(_phase)?\.nii\.gz")
FMAP = re.compile(r"(AP|PA|FieldMap|Mag)_S[0-9]+_R[0-9]+\.nii\.gz")


def numeric(value):
    return type(value) in (int, float) and math.isfinite(value)


def clean_sidecar(path):
    if not path.exists():
        return {}
    metadata = json.loads(path.read_text())
    if not isinstance(metadata, dict):
        raise ValueError("Expected a JSON object in an imaging sidecar")
    out = {}
    for key, value in metadata.items():
        if key in NUMERIC:
            valid = numeric(value)
        elif key in BOOLEAN:
            valid = type(value) is bool
        elif key == "SliceTiming":
            valid = isinstance(value, list) and all(numeric(x) for x in value)
        elif key in ("PhaseEncodingDirection", "SliceEncodingDirection"):
            valid = isinstance(value, str) and value in DIRECTIONS
        elif key == "Denoising" and value == "NORDIC":
            valid = True
        else:
            continue
        if not valid:
            raise ValueError(f"Invalid acquisition metadata for {key}")
        out[key] = value
    return out


def clean_nifti(src, dst):
    """Copy the exact unscaled voxel payload; discard extensions and trailing bytes."""
    img = nib.load(src)
    if not isinstance(img, (nib.Nifti1Image, nib.Nifti2Image)):
        raise ValueError("Expected a single-file NIfTI")
    header = img.header.copy()
    for field in ("descrip", "aux_file", "intent_name", "db_name", "data_type", "unused_str"):
        if field in header:
            header[field] = b""
    header.extensions.clear()
    header.set_slope_inter(img.dataobj.slope, img.dataobj.inter)
    header.set_data_offset(header.sizeof_hdr + 4)
    remaining = math.prod(img.shape) * header.get_data_dtype().itemsize
    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rb") as reader, dst.open("xb") as raw:
        reader.seek(img.dataobj.offset)
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=4, mtime=0) as writer:
            header.write_to(writer)
            while remaining:
                block = reader.read(min(4 * 1024 * 1024, remaining))
                if not block:
                    raise ValueError("Truncated NIfTI voxel data")
                writer.write(block)
                remaining -= len(block)


def same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=0.001, rtol=0)


def fsl(cmd, cwd):
    env = dict(os.environ, FSLOUTPUTTYPE="NIFTI_GZ", TMPDIR=str(cwd))
    subprocess.run(cmd, cwd=cwd, env=env, check=True)


def fs(cmd, cwd):
    home = os.environ.get("MIDEFACE_HOME") or os.environ.get("FREESURFER_HOME", "")
    if not home or not (Path(home) / "bin/mideface").is_file():
        raise ValueError("The mideface method needs an external MiDeFace installation. Set MIDEFACE_HOME.")
    env = dict(os.environ, FREESURFER_HOME=home, FS_OVERRIDE="1", TMPDIR=str(cwd))
    setup = 'source "$FREESURFER_HOME/SetUpFreeSurfer.sh" >/dev/null && exec "$@"'
    subprocess.run(["bash", "-c", setup, "mideface", *cmd], cwd=cwd, env=env, check=True)


def make_t1_mask(src, work, method):
    # Short, controlled names also work with older shell tools on paths with spaces.
    (work / "input.nii.gz").symlink_to(src.resolve())
    if method == "scramble":
        return surface_scramble_mask(src, work)
    if method == "mideface":
        fs(["mideface", "--i", "input.nii.gz", "--o", "processed.nii.gz",
            "--facemask", "labels.mgz", "--tmpdir", "scratch", "--no-pics",
            "--threads", str(max(1, int(os.environ.get("MIDEFACE_THREADS", "2"))))], work)
        return work / "labels.mgz"
    fsl(["fslreorient2std", "input.nii.gz", "oriented.nii.gz"], work)
    fsl(["fsl_deface", "oriented.nii.gz", "defaced.nii.gz", "-d", "keep.nii.gz"], work)
    keep = nib.load(work / "keep.nii.gz")
    oriented = nib.load(work / "oriented.nii.gz")
    cut = nib.load(work / "defaced.nii.gz")
    if not same_grid(keep, oriented) or not same_grid(cut, oriented):
        raise ValueError("FSL returned an unexpected output grid")
    raw = np.asarray(oriented.dataobj)
    retained = np.asarray(keep.dataobj)
    # FSL 6 saves its KEEP mask. Verify polarity against the actual defaced image.
    if not np.isin(retained, [0, 1]).all() or not np.allclose(raw * retained, np.asarray(cut.dataobj)):
        raise ValueError("Unexpected FSL keep-mask semantics or inconsistent defaced volume")
    img = nib.load(src)
    face = nib.Nifti1Image((retained == 0).astype("u1"), keep.affine)
    rotation = ornt_transform(io_orientation(face.affine), io_orientation(img.affine))
    native = face.as_reoriented(rotation)
    if not same_grid(native, img):
        raise ValueError("FSL reorientation was not a voxel-axis permutation of the native T1w")
    dest = work / "face.nii.gz"
    nib.save(native, dest)
    return dest


def surface_scramble_mask(src, work):
    """Locate a shallow band along the exterior face and ears using native T1w anatomy."""
    img = nib.load(src)
    # Estimate skin and brain landmarks on a physical, axis-aligned RAS grid.
    # This grid is only for locating voxels. The export always uses native data.
    head = resample_to_output(img, voxel_sizes=(2, 2, 2), order=1)
    nib.save(head, work / "head.nii.gz")
    fsl(["bet", "head.nii.gz", "brain", "-R", "-m"], work)
    brain_img = nib.load(work / "brain_mask.nii.gz")
    if not same_grid(head, brain_img):
        raise ValueError("Unexpected brain mask geometry")
    brain = np.asarray(brain_img.dataobj) > 0
    if not brain.any() or brain.all():
        raise ValueError("Cannot locate the face without a usable brain mask")
    data = np.asarray(head.dataobj, dtype=np.float32)
    level = np.median(data[brain])
    if not np.isfinite(level) or level <= 0:
        raise ValueError("Cannot estimate a skin threshold from the T1w")
    support = gaussian_filter(data, 0.65) > 0.16 * level
    regions, count = label(binary_closing(support, iterations=2))
    if not count:
        raise ValueError("No head foreground to scramble")
    # Select the head component overlapping the brain, excluding unrelated
    # bright structures (e.g., a head support) in the field of view.
    overlaps = np.bincount(regions[brain], minlength=count + 1)[1:]
    if not overlaps.any():
        raise ValueError("Head foreground and brain mask do not overlap")
    skin = regions == (1 + overlaps.argmax())
    coords = np.nonzero(brain)
    low, high = np.percentile(coords, [1, 99], axis=1)
    width, length, height = high - low
    if min(width, length, height) < 8:
        raise ValueError("Insufficient anatomical coverage for facial scrambling")
    cx, cy, _ = (low + high) / 2
    x, y, z = np.ogrid[:skin.shape[0], :skin.shape[1], :skin.shape[2]]

    # Anterior surface along each RAS anterior-posterior ray. Positive depth
    # runs into the head. Select up to 12 mm of facial and 8 mm of ear tissue.
    front = skin.shape[1] - 1 - np.argmax(skin[:, ::-1, :], axis=1)
    depth = front[:, None, :] - y
    face_oval = ((x - cx) / (0.56 * width)) ** 2 + ((z - low[2] - 0.07 * height) / (0.52 * height)) ** 2
    selected = (face_oval <= 1) & (depth >= 0) & (depth <= 6) & skin.any(axis=1)[:, None, :]
    selected &= y > cy + 0.08 * length

    # Locate the two lateral skin surfaces over the ear region independently.
    left = np.argmax(skin, axis=0)[None, :, :]
    right = skin.shape[0] - 1 - np.argmax(skin[::-1], axis=0)[None, :, :]
    ear_oval = ((y - cy + 0.03 * length) / (0.18 * length)) ** 2 + ((z - low[2] - 0.26 * height) / (0.24 * height)) ** 2
    lateral_depth = np.minimum(x - left, right - x)
    selected |= (ear_oval <= 1) & (lateral_depth >= 0) & (lateral_depth <= 4) & skin.any(axis=0)[None, :, :]
    # Keep a 6 mm buffer from the estimated brain at 2 mm grid spacing.
    selected &= skin & (distance_transform_edt(~brain) > 3)
    if not (selected & skin).any():
        raise ValueError("No superficial facial tissue could be localized")
    native = resample_from_to(nib.Nifti1Image(selected.astype("u1"), head.affine),
                              (img.shape, img.affine), order=0)
    dest = work / "face.nii.gz"
    nib.save(native, dest)
    return dest


def fill_masked(src, mask, out, method):
    img, mask_img = nib.load(src), nib.load(mask)
    if len(img.shape) != 3 or not same_grid(img, mask_img):
        raise ValueError("Face mask must be on the native 3D anatomical grid")
    data = np.asanyarray(img.dataobj)
    face = np.asarray(mask_img.dataobj) > 0
    if not face.any() or face.all() or not np.any(data[face] != 0):
        raise ValueError("Face mask has no usable anatomical overlap")
    if method == "scramble":
        # Refine on the original grid and contrast, including after T2w mask
        # transfer. Air and low signal cannot be donors or recipients.
        sample = data[::3, ::3, ::3]
        positive = sample[sample > 0]
        if not positive.size:
            raise ValueError("No positive tissue signal for facial scrambling")
        floor = 0.12 * np.percentile(positive, 98)
        tissue = face & (data > floor)
        if np.count_nonzero(tissue) < 2:
            raise ValueError("No usable superficial foreground tissue")
        # Shuffle stored values and keep the original NIfTI intensity encoding.
        # Together these preserve the exact input histogram, zero support and
        # every unselected voxel, including for scaled integer NIfTIs.
        stored = np.array(img.dataobj.get_unscaled())
        stored[tissue] = np.random.default_rng().permutation(stored[tissue])
        result = type(img)(stored, img.affine, img.header.copy())
        result.header.set_slope_inter(img.dataobj.slope, img.dataobj.inter)
    elif method == "deface":
        edited = np.array(data)
        edited[face] = 0
        result = type(img)(edited, img.affine, img.header.copy())
        result.set_data_dtype(edited.dtype)
        result.header.set_slope_inter(1, 0)
    else:
        raise ValueError("Expected deface or scramble")
    nib.save(result, out)


def export_anatomy(src, dest, work, method, ref=None):
    work.mkdir()
    full = nib.load(src)
    if len(full.shape) == 4 and full.shape[-1] == 1:
        # A single-frame series is also a valid anatomical import. Present
        # the external tools with a 3D image and restore the original shape.
        src = work / "single_frame.nii.gz"
        frame = type(full)(full.dataobj.get_unscaled()[..., 0], full.affine, full.header.copy())
        frame.header.set_slope_inter(full.dataobj.slope, full.dataobj.inter)
        nib.save(frame, src)
    img = nib.load(src)
    if len(img.shape) != 3 or not (img.header["qform_code"] or img.header["sform_code"]):
        raise ValueError("Face processing requires a 3D anatomical image with defined orientation")
    if ref is None:
        mask = make_t1_mask(src, work, method)
    else:
        t1, mask = ref
        (work / "input.nii.gz").symlink_to(src.resolve())
        (work / "reference.nii.gz").symlink_to(t1.resolve())
        if method != "mideface":
            (work / "reference_mask.nii.gz").symlink_to(mask)
            fsl(["flirt", "-in", "reference.nii.gz", "-ref", "input.nii.gz",
                 "-dof", "6", "-cost", "mutualinfo", "-omat", "t1_to_t2.mat"], work)
            fsl(["flirt", "-in", "reference_mask.nii.gz", "-ref", "input.nii.gz",
                 "-applyxfm", "-init", "t1_to_t2.mat", "-interp", "nearestneighbour",
                 "-out", "face.nii.gz"], work)
            mask = work / "face.nii.gz"
        else:
            (work / "labels.mgz").symlink_to(mask)
            fs(["mri_coreg", "--mov", "input.nii.gz", "--targ", "reference.nii.gz",
                "--reg", "t2_to_t1.lta"], work)
            fs(["mideface", "--apply", "input.nii.gz", "labels.mgz", "t2_to_t1.lta",
                "processed.nii.gz"], work)
    processed = work / "processed.nii.gz"
    if method != "mideface":
        fill_masked(src, mask, processed, method)
    original, result = nib.load(src), nib.load(processed)
    if not same_grid(original, result):
        raise ValueError("Processed anatomy changed grid")
    values = np.asarray(result.dataobj)
    before = np.asarray(original.dataobj)
    if not np.isfinite(values).all() or not values.any() or not np.any(values != before):
        raise ValueError("Empty, invalid or unchanged processed anatomy")
    if len(full.shape) == 4:
        stored = result.dataobj.get_unscaled()[..., None]
        expanded = type(full)(stored, full.affine, full.header.copy())
        expanded.set_data_dtype(stored.dtype)
        expanded.header.set_slope_inter(result.dataobj.slope, result.dataobj.inter)
        processed = work / "processed_4d.nii.gz"
        nib.save(expanded, processed)
    clean_nifti(processed, dest)
    return work / "input.nii.gz", mask


def write_sidecar(source_image, dest_image, extra=None):
    def sidecar(image):
        return image.with_name(image.name[:-7] + ".json")
    data = clean_sidecar(sidecar(source_image))
    data.update(extra or {})
    if data:
        sidecar(dest_image).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    return data


def export_functionals(subject, stage):
    root = subject / "func/unprocessed"
    count = 0
    for index, task in enumerate(sorted(root.glob("*")), 1):
        if not task.is_dir() or task.is_symlink():
            continue
        label = task.name if task.name in STANDARD_TASKS else f"task{index}"
        for side in task.glob("session_*/run_*/*.json"):
            if RUN_IMAGE.fullmatch(side.stem + ".nii.gz") and not side.with_suffix(".nii.gz").is_file():
                raise ValueError("An echo sidecar has no image; complete the private import first")
        for src in sorted(task.glob("field_maps/*.nii.gz")) + sorted(task.glob("session_*/run_*/*.nii.gz")):
            match = RUN_IMAGE.fullmatch(src.name)
            if src.parent.name == "field_maps" and FMAP.fullmatch(src.name):
                rel = Path("field_maps", src.name)
            elif match:
                prefix, session, run, echo, phase = match.groups()
                if src.parent.name != f"run_{run}" or src.parent.parent.name != f"session_{session}":
                    raise ValueError("Unexpected session/run layout")
                safe_prefix = "SBref" if prefix.lower() == "sbref" else label.capitalize()
                rel = Path(f"session_{session}", f"run_{run}",
                           f"{safe_prefix}_S{session}_R{run}_E{echo}{phase or ''}.nii.gz")
            else:
                raise ValueError("Unrecognized imaging filename in organized functional inputs")
            dst = stage / "func/unprocessed" / label / rel
            clean_nifti(src, dst)
            metadata = write_sidecar(src, dst)
            if metadata.get("Denoising") == "NORDIC":
                (dst.parent / "NORDIC_DENOISING.txt").write_text("NORDIC denoising: yes\n")
            count += 1
    return count


def export(source, dest, method):
    source = source.resolve(strict=True)
    dest = dest.absolute()
    target = dest.resolve()
    if target == source or source in target.parents or target in source.parents:
        raise ValueError("Choose a separate destination outside the private subject")
    if os.path.lexists(dest):
        raise ValueError("Destination already exists; choose a new coded export directory")
    image_only = source.is_file()
    if image_only:
        if not source.name.endswith(".nii.gz"):
            raise ValueError("Single-image mode expects a T1w .nii.gz")
        t1s, t2s = [source], []
    else:
        def anatomicals(kind):
            files = sorted((source / "anat/unprocessed" / kind).glob("*.nii.gz"))
            if any(not ANAT_NAME.fullmatch(p.name) or not p.name.startswith(kind + "_") for p in files):
                raise ValueError("Unrecognized anatomical filename")
            return files
        t1s, t2s = anatomicals("T1w"), anatomicals("T2w")
    if not t1s:
        raise ValueError("At least one organized T1w is required to locate the face")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".deid-") as staging, \
            tempfile.TemporaryDirectory(prefix="mefmri-face-") as scratch:
        stage = Path(staging) / "export"
        stage.mkdir(mode=0o700)
        refs = {}
        images = [("T1w", p) for p in t1s] + [("T2w", p) for p in t2s]
        for kind, src in images:
            name = "T1w_1.nii.gz" if image_only else src.name
            number = ANAT_NAME.fullmatch(name).group(2)
            dst = stage / "anat/unprocessed" / kind / name
            ref = None
            if kind == "T2w":
                # Each T2w is independently registered even if array dimensions agree.
                ref = refs.get(number, next(iter(refs.values())))
            geometry = export_anatomy(src, dst, Path(scratch) / (kind + number), method, ref)
            if kind == "T1w":
                refs[number] = geometry
            privacy = {"FaceScrambled": True} if method == "scramble" else {"Defaced": True}
            write_sidecar(src, dst, privacy)
        count = 0 if image_only else export_functionals(source, stage)
        report = {"face_method": method,
                  "backend": {"deface": "FSL fsl_deface", "scramble": "superficial facial voxel permutation v2",
                              "mideface": "FreeSurfer MiDeFace"}[method], "anatomicals": len(images),
                  "functional_and_fieldmap_images": count, "visual_review": "pending"}
        (stage / "deidentification.json").write_text(json.dumps(report, indent=2) + "\n")
        # Linux renameat2 makes publication atomic even if another exporter
        # (or an empty destination directory) appears after our initial check.
        rename = ctypes.CDLL(None, use_errno=True).renameat2
        at_fdcwd, rename_noreplace = -100, 1
        if rename(at_fdcwd, os.fsencode(stage), at_fdcwd, os.fsencode(dest), rename_noreplace):
            err = ctypes.get_errno()
            raise OSError(err, os.strerror(err), dest)
    print(f"Export complete. Visual review pending. {dest}")


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Private organized subject, or one T1w .nii.gz")
    parser.add_argument("destination", type=Path, help="New coded export directory")
    parser.add_argument("--face-method", choices=("deface", "scramble", "mideface"), default="deface",
                        help="Face processing method (default: FSL fsl_deface)")
    args = parser.parse_args()
    try:
        export(args.source, args.destination, args.face_method)
    except (OSError, ValueError, subprocess.CalledProcessError, nib.filebasedimages.ImageFileError) as exc:
        parser.exit(2, f"De-identification failed: {exc}\n")


if __name__ == "__main__":
    main()
