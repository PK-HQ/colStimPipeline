"""Read-only saved-draw January contrast diagnostic; no model or resampling calls."""
import argparse
import csv
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import sys

import numpy as np

MODELS = ("N0", "N1", "N2", "N3")
PAIRS = ((0, "T0"), (0, "T90"), (90, "T0"), (90, "T90"))


class SavedMat:
    """Minimal read-only HDF5 numeric/reference access for MATLAB v7.3 files."""
    def __init__(self, path, library):
        self.directory = os.add_dll_directory(str(Path(library).parent)) if os.name == "nt" else None
        self.h = ct.CDLL(str(library))
        hid = ct.c_longlong
        specs = {
            "H5open": (ct.c_int, []),
            "H5Fopen": (hid, [ct.c_char_p, ct.c_uint, hid]),
            "H5Dopen2": (hid, [hid, ct.c_char_p, hid]),
            "H5Dget_space": (hid, [hid]), "H5Dget_type": (hid, [hid]),
            "H5Sget_simple_extent_ndims": (ct.c_int, [hid]),
            "H5Sget_simple_extent_dims": (ct.c_int, [hid, ct.POINTER(ct.c_ulonglong), ct.c_void_p]),
            "H5Tget_size": (ct.c_size_t, [hid]), "H5Tget_class": (ct.c_int, [hid]),
            "H5Dread": (ct.c_int, [hid, hid, hid, hid, hid, ct.c_void_p]),
            "H5Rdereference2": (hid, [hid, hid, ct.c_int, ct.c_void_p]),
        }
        specs.update({name: (ct.c_int, [hid]) for name in ("H5Dclose", "H5Sclose", "H5Tclose", "H5Fclose")})
        for name, (restype, args) in specs.items():
            fn = getattr(self.h, name); fn.restype = restype; fn.argtypes = args
        self.h.H5open()
        self.file = self.h.H5Fopen(str(path).encode("utf-8"), 0, 0)
        if self.file < 0:
            raise OSError("Cannot open saved MAT read-only: " + str(path))

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.h.H5Fclose(self.file)
        if self.directory is not None:
            self.directory.close()

    def _read(self, dataset):
        space = self.h.H5Dget_space(dataset)
        dtype = self.h.H5Dget_type(dataset)
        try:
            rank = self.h.H5Sget_simple_extent_ndims(space)
            dims = (ct.c_ulonglong * rank)()
            self.h.H5Sget_simple_extent_dims(space, dims, None)
            width = self.h.H5Tget_size(dtype); kind = self.h.H5Tget_class(dtype)
            count = math.prod(dims)
            data = ct.create_string_buffer(count * width)
            if self.h.H5Dread(dataset, dtype, 0, 0, 0, data) < 0:
                raise OSError("HDF5 dataset read failed")
            if kind == 1 and width == 8:
                # HDF5 dimensions are reversed relative to MATLAB.
                return np.frombuffer(data.raw, dtype="<f8").reshape(tuple(dims)).T.copy()
            if kind == 7:
                output = []
                for k in range(count):
                    referenced = self.h.H5Rdereference2(self.file, 0, 0, ct.byref(data, k * width))
                    if referenced < 0:
                        raise OSError("Saved object reference could not be opened")
                    try:
                        output.append(self._read(referenced))
                    finally:
                        self.h.H5Dclose(referenced)
                return output
            raise ValueError("Only saved numeric doubles/object references are expected here")
        finally:
            self.h.H5Tclose(dtype); self.h.H5Sclose(space)

    def get(self, name):
        dataset = self.h.H5Dopen2(self.file, name.encode("utf-8"), 0)
        if dataset < 0:
            raise ValueError("Missing saved dataset " + name)
        try:
            return self._read(dataset)
        finally:
            self.h.H5Dclose(dataset)


def contrast_matrix(rows):
    """Columns map the original eight PointID-ordered effects to four pairs."""
    if len(rows) != 8 or sorted(int(r["PointID"]) for r in rows) != list(range(1, 9)):
        raise ValueError("Require exactly the original eight unique PointIDs")
    keys = [(int(r["VisualOrientation"]), int(r["Contrast"]), r["Target"]) for r in rows]
    expected = {(v, c, t) for v, t in PAIRS for c in (0, 40)}
    if set(keys) != expected or len(set(keys)) != 8:
        raise ValueError("Missing/duplicate exact visual-contrast-target identity")
    lookup = {key: int(row["PointID"]) - 1 for key, row in zip(keys, rows)}
    matrix = np.zeros((8, 4))
    for j, (visual, target) in enumerate(PAIRS):
        sign = -1 if target == "T0" else 1
        matrix[lookup[(visual, 40, target)], j] = sign
        matrix[lookup[(visual, 0, target)], j] = -sign
    return matrix


def summarize(draws, empirical, predictions, rows):
    draws = np.asarray(draws, dtype=float)
    empirical = np.asarray(empirical, dtype=float)
    predictions = np.asarray(predictions, dtype=float)
    if draws.ndim != 2 or draws.shape[1] != 8 or draws.shape[0] < 2:
        raise ValueError("Expected saved bootstrap replicates by eight points")
    if empirical.shape != (8,) or predictions.shape != (8, 4):
        raise ValueError("Expected eight empirical points and four saved model columns")
    if not all(np.isfinite(x).all() for x in (draws, empirical, predictions)):
        raise ValueError("No nonfinite values may be omitted")
    matrix = contrast_matrix(rows)
    # Apply ALL columns to each SAME saved replicate; no marginal resampling.
    pair_draws = draws @ matrix
    modulation_draws = np.column_stack((pair_draws, pair_draws.mean(axis=1)))
    point = empirical @ matrix
    model = matrix.T @ predictions
    point = np.append(point, point.mean())
    model = np.vstack((model, model.mean(axis=0)))
    full_matrix = np.column_stack((matrix, matrix.mean(axis=1)))
    # Same percentile interpolation as the accepted MATLAB bootstrap.
    sorted_draws = np.sort(modulation_draws, axis=0)
    def percentile(p):
        position = (len(draws) - 1) * p
        a = int(math.floor(position)); b = int(math.ceil(position))
        return sorted_draws[a] + (position - a) * (sorted_draws[b] - sorted_draws[a])
    return {
        "matrix": full_matrix, "draws": modulation_draws,
        "empirical": point, "predictions": model,
        "se": modulation_draws.std(axis=0, ddof=1),
        "ci": np.vstack((percentile(.025), percentile(.975))).T,
        "positive_count": (modulation_draws > 0).sum(axis=0),
        "fraction_positive": (modulation_draws > 0).mean(axis=0),
        "zero_count": (modulation_draws == 0).sum(axis=0),
        "covariance": np.cov(modulation_draws, rowvar=False),
    }


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_mat_v5(path, arrays):
    """Portable MATLAB Level-5 numeric export, readable in R2018b and later."""
    def element(kind, payload):
        return struct.pack("<II", kind, len(payload)) + payload + b"\0" * (-len(payload) % 8)
    header = b"MATLAB 5.0 MAT-file, January saved-bootstrap additive contrast diagnostic"
    with Path(path).open("wb") as out:
        out.write(header.ljust(116, b" ") + b"\0" * 8 + struct.pack("<H", 0x100) + b"IM")
        for name, value in arrays.items():
            value = np.asarray(value, dtype="<f8")
            if value.ndim == 0:
                value = value.reshape(1, 1)
            elif value.ndim == 1:
                value = value.reshape(-1, 1)
            if value.ndim != 2:
                raise ValueError("MAT export accepts numeric matrices")
            flags = element(6, struct.pack("<II", 6, 0))
            dims = element(5, struct.pack("<ii", *value.shape))
            label = element(1, name.encode("ascii"))
            data = element(9, value.tobytes(order="F"))
            out.write(element(14, flags + dims + label + data))


def plot_summary(stats, output):
    """One compact vector figure, drawn with ReportLab graphics."""
    from reportlab.graphics.shapes import Drawing, Rect, Line, String, Circle, Group
    from reportlab.graphics import renderSVG
    from reportlab.lib.colors import HexColor
    width, height = 1000, 480
    drawing = Drawing(width, height)
    drawing.add(Rect(0, 0, width, height, fillColor=HexColor("#ffffff"), strokeColor=None))
    drawing.add(String(65, 449, "Contrast modulation of the signed orientation-selective opto effect",
                       fontName="Helvetica-Bold", fontSize=19))
    drawing.add(String(65, 427, "Target aligned: s_target x (Delta40 - Delta0); 5,000 existing bootstrap replicates",
                       fontSize=11, fillColor=HexColor("#555555")))
    left, bottom, top, right = 90, 92, 365, 970
    values = np.concatenate((stats["ci"].ravel(), stats["predictions"].ravel(), [0])) * 1e4
    step = max(1, math.ceil((values.max() - values.min()) / 6))
    lower = math.floor(values.min() / step) * step
    upper = math.ceil(values.max() / step) * step
    if lower == upper:
        upper = lower + step
    def y(value):
        return bottom + (value - lower) / (upper - lower) * (top - bottom)
    centers = np.linspace(left + 75, right - 75, 5)
    drawing.add(Rect(centers[4] - 78, bottom, 156, top-bottom,
                     fillColor=HexColor("#f0f3f6"), strokeColor=None))
    for tick in np.arange(lower, upper + step/2, step):
        color = HexColor("#888888") if tick == 0 else HexColor("#dddddd")
        drawing.add(Line(left, y(tick), right, y(tick), strokeColor=color, strokeWidth=.8))
        drawing.add(String(left-12, y(tick)-4, "%g" % tick, textAnchor="end", fontSize=10))
    drawing.add(Line(left, bottom, left, top, strokeColor=HexColor("#333333")))
    label = Group(String(0, 0, "Aligned selective-effect modulation (10^-4 dF/F)", textAnchor="middle", fontSize=12))
    label.translate(23, (bottom+top)/2); label.rotate(90); drawing.add(label)
    colors = [HexColor(x) for x in ("#0072B2", "#D55E00", "#009E73", "#CC79A7")]
    legend_x = 80
    drawing.add(Circle(legend_x, 397, 3, fillColor=HexColor("#111111"), strokeColor=None))
    drawing.add(String(legend_x+9, 393, "Empirical / percentile 95% CI", fontSize=10))
    for j, model in enumerate(MODELS):
        x = 345 + j*77
        drawing.add(Rect(x, 393, 7, 7, fillColor=colors[j], strokeColor=None))
        drawing.add(String(x+13, 393, model, fontSize=10))
    labels = ("V0 / T0", "V0 / T90", "V90 / T0", "V90 / T90", "Mean of four")
    for i, center in enumerate(centers):
        lo, hi = stats["ci"][i] * 1e4
        drawing.add(Line(center, y(lo), center, y(hi), strokeColor=HexColor("#111111"), strokeWidth=1.5))
        for bound in (lo, hi):
            drawing.add(Line(center-6, y(bound), center+6, y(bound), strokeColor=HexColor("#111111"), strokeWidth=1.5))
        drawing.add(Circle(center, y(stats["empirical"][i]*1e4), 4,
                           fillColor=HexColor("#111111"), strokeColor=None))
        for j, offset in enumerate((-24, -9, 9, 24)):
            drawing.add(Rect(center+offset-3, y(stats["predictions"][i,j]*1e4)-3, 6, 6,
                             fillColor=colors[j], strokeColor=None))
        drawing.add(String(center, 69, labels[i], textAnchor="middle", fontName="Helvetica-Bold", fontSize=11))
        drawing.add(String(center, 48, "Bootstrap >0: %.4f" % stats["fraction_positive"][i],
                           textAnchor="middle", fontSize=10))
    drawing.add(String(65, 16, "Positive = stronger target-aligned selective effect at 40%; each delta already subtracts its matched visual baseline.",
                       fontSize=10, fillColor=HexColor("#555555")))
    renderSVG.drawToFile(drawing, str(output))


def run(input_dir, output_dir, library):
    source = Path(input_dir).resolve(); output = Path(output_dir).resolve()
    names = ("januaryNeuralFit.mat", "januaryNeuralBootstrap.mat", "januaryNeuralUncertainty.csv",
             "januaryNeuralFitPredictions.csv", "januaryNeuralFitMetrics.csv")
    hashes = {name: sha256(source/name) for name in names}
    rows = read_csv(source/"januaryNeuralUncertainty.csv")
    contrast_matrix(rows)  # Validate identities before interpreting any columns.
    rows = sorted(rows, key=lambda r: int(r["PointID"]))
    empirical = np.array([float(r["EmpiricalDelta"]) for r in rows])
    with SavedMat(source/"januaryNeuralFit.mat", library) as saved:
        draws = saved.get("/result/Bootstrap/Deltas")
        seed = int(saved.get("/result/Options/Seed").item())
        count = int(saved.get("/result/Options/Replicates").item())
        model_values = saved.get("/result/Fit/Models/Prediction")
        parameters = saved.get("/result/Fit/Models/Parameters")
    with SavedMat(source/"januaryNeuralBootstrap.mat", library) as saved:
        np.testing.assert_array_equal(draws, saved.get("/boot/Deltas"))
        assert seed == int(saved.get("/boot/Seed").item())
        assert count == int(saved.get("/boot/Replicates").item()) == draws.shape[0]
    predictions = np.column_stack([value.ravel(order="F") for value in model_values])
    recorded = read_csv(source/"januaryNeuralFitPredictions.csv")
    metrics = read_csv(source/"januaryNeuralFitMetrics.csv")
    if len(recorded) != 32 or [m["Model"] for m in metrics] != list(MODELS):
        raise ValueError("Expected saved N0-N3 model ordering")
    for j, model in enumerate(MODELS):
        entries = sorted([r for r in recorded if r["Model"] == model], key=lambda r: int(r["PointID"]))
        if [int(r["PointID"]) for r in entries] != list(range(1,9)):
            raise ValueError("Missing saved model point identity")
        for point, row in zip(rows, entries):
            for field in ("PointID", "R4Condition", "R2Condition", "Target", "VisualOrientation", "Contrast"):
                assert point[field] == row[field], "Saved point identity mismatch"
        np.testing.assert_allclose(predictions[:,j], [float(r["Prediction"]) for r in entries], rtol=0, atol=1e-15)
        np.testing.assert_allclose(parameters[j].ravel(), [float(metrics[j]["gOpto1"]), float(metrics[j]["etaNorm"])],
                                   rtol=0, atol=1e-13)
    stats = summarize(draws, empirical, predictions, rows)
    # Runtime check that the covariance was propagated through the linear transform.
    np.testing.assert_allclose(stats["covariance"], stats["matrix"].T @ np.cov(draws, rowvar=False) @ stats["matrix"],
                               rtol=1e-12, atol=1e-20)
    np.testing.assert_allclose(stats["draws"][:,4], stats["draws"][:,:4].mean(axis=1), rtol=0, atol=0)
    output.mkdir(parents=True, exist_ok=True)
    columns = ["Pair", "VisualOrientation", "Target", "EmpiricalModulation", "BootstrapSE",
               "CI95Low", "CI95High", "FractionPositive", "PositiveDraws", "TotalDraws",
               "N0", "N1", "N2", "N3"]
    results = []
    for i in range(5):
        pair = "V%d_%s" % PAIRS[i] if i < 4 else "MeanOfFour"
        row = dict(zip(columns, [pair, PAIRS[i][0] if i < 4 else "Both",
                   PAIRS[i][1] if i < 4 else "Combined", stats["empirical"][i], stats["se"][i],
                   *stats["ci"][i], stats["fraction_positive"][i], int(stats["positive_count"][i]), count,
                   *stats["predictions"][i]]))
        results.append(row)
    with (output/"januaryContrastModulation.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns); writer.writeheader(); writer.writerows(results)
    write_mat_v5(output/"januaryContrastModulation.mat", {
        "ContrastModulationDraws": stats["draws"], "ContrastMatrix": stats["matrix"],
        "EmpiricalModulation": stats["empirical"], "ModelModulation": stats["predictions"],
        "BootstrapSE": stats["se"], "PercentileCI95": stats["ci"],
        "FractionPositive": stats["fraction_positive"], "Covariance": stats["covariance"],
        "Seed": seed, "Replicates": count, "SourcePointIDs": np.arange(1,9),
        "SourceR4Conditions": [int(r["R4Condition"]) for r in rows],
        "SourceR2Conditions": [int(r["R2Condition"]) for r in rows],
    })
    plot_summary(stats, output/"januaryContrastModulation.svg")
    for name in names:
        assert hashes[name] == sha256(source/name), "Original input was modified"
    manifest = {
        "SourceDirectory": str(source), "SourceSHA256": hashes,
        "SeedOfExistingDraws": seed, "Replicates": count, "NewBootstrapDrawsGenerated": 0,
        "Definition": "s_target*(Delta40-Delta0); T0=-1, T90=+1",
        "Observable": "Contrast modulation of the signed orientation-selective opto effect; each delta is patterned-opto-plus-visual minus matched-baseline-plus-visual at the same visual orientation and contrast.",
        "InterpretationLimit": "Not total optogenetic/neural amplification or superadditivity. Separate matched-baseline common-mode/total-response analysis is needed before claims about optogenetic subadditivity or normalization; that analysis is not performed here.",
        "RowOrder": [r["Pair"] for r in results], "ModelOrder": list(MODELS),
        "Combination": "Simple unweighted mean of four modulations within each existing replicate",
        "Covariance": "Original replicate pairing preserved; no independent marginal recombination",
        "ProbabilityInterpretation": "Empirical fraction of saved bootstrap replicates >0; not a posterior probability or calibrated p-value",
        "UncertaintyScope": "Original trial bootstrap conditional on frozen calibration/maps; excludes calibration uncertainty and cross-run drift",
        "Percentiles": "Linear interpolation at zero-based (B-1)*p, matching the saved MATLAB bootstrap",
        "EmpiricalPositivePairs": int((stats["empirical"][:4]>0).sum()),
        "N3PositivePairs": int((stats["predictions"][:4,3]>0).sum()),
        "SourcePointIdentities": [{k:r[k] for k in ("PointID","R4Condition","R2Condition","VisualOrientation","Contrast","Target")} for r in rows],
        "Python": sys.version, "NumPy": np.__version__, "HDF5Library": str(library),
    }
    (output/"januaryContrastModulationProvenance.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir"); parser.add_argument("output_dir")
    parser.add_argument("--hdf5-library", required=True)
    args = parser.parse_args()
    run(args.input_dir, args.output_dir, args.hdf5_library)
