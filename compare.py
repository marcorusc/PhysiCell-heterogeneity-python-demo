"""Run the unchanged C++ sample and demo.py, compare saved states, make a movie."""
import argparse
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import re
import struct
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / ".deps/physicellpy"
SAMPLE = SOURCE / "PhysiCell-development/sample_projects/heterogeneity"


def read_mat(path):
    """Read the real, little-endian double MAT-v4 files PhysiCell writes."""
    matrices = {}
    with path.open("rb") as stream:
        while header := stream.read(20):
            if len(header) != 20:
                raise ValueError(f"Truncated header: {path}")
            kind, rows, cols, imaginary, length = struct.unpack("<5i", header)
            if kind != 0 or imaginary or min(rows, cols) < 0 or length < 1:
                raise ValueError(f"Unsupported MAT encoding: {path}")
            name = stream.read(length).rstrip(b"\0").decode("ascii")
            values = np.frombuffer(stream.read(rows * cols * 8), dtype="<f8")
            if values.size != rows * cols or not np.isfinite(values).all():
                raise ValueError(f"Truncated or nonfinite data: {path}")
            if name in matrices:
                raise ValueError(f"Duplicate matrix: {path}: {name}")
            matrices[name] = values.reshape((rows, cols), order="F")
    if not matrices:
        raise ValueError(f"No matrices: {path}")
    return matrices


def snapshot_xml(path):
    root = ET.parse(path).getroot()
    metadata = root.find("metadata")
    for tag in ("created", "last_modified", "current_runtime"):
        node = metadata.find(tag)
        if node is not None:
            metadata.remove(node)

    def semantic(node):
        return (node.tag, sorted(node.attrib.items()), (node.text or "").strip(),
                [semantic(child) for child in node])

    return semantic(root)


def svg_without_runtime(path):
    text = path.read_text()
    return re.sub(r"\d+ days, \d+ hours, \d+ minutes, and [\d.]+ seconds",
                  "WALL_CLOCK_RUNTIME", text)


def scientific_files(folder):
    return {p.name for p in folder.iterdir()
            if p.name.startswith(("initial", "output", "final"))
            and p.suffix in (".mat", ".xml", ".txt")}


def compare(left, right):
    """Require exact equality: every MAT value, graph, and snapshot XML field."""
    names = scientific_files(left)
    other = scientific_files(right)
    differences, values, matrices = [], 0, 0
    if names != other:
        differences.append({"file_set": sorted(names ^ other)})
    for name in sorted(names & other):
        a, b = left / name, right / name
        if a.suffix == ".mat":
            aa, bb = read_mat(a), read_mat(b)
            if aa.keys() != bb.keys():
                differences.append({"file": name, "reason": "matrix names"})
                continue
            for key, array in aa.items():
                other_array = bb[key]
                matrices += 1
                values += array.size
                if array.shape != other_array.shape:
                    differences.append({"file": name, "matrix": key, "reason": "shape"})
                elif not np.array_equal(array, other_array):
                    differences.append({"file": name, "matrix": key,
                                        "unequal_values": int(np.count_nonzero(array != other_array)),
                                        "max_absolute_difference": float(np.max(np.abs(array - other_array)))})
        elif a.suffix == ".xml":
            if snapshot_xml(a) != snapshot_xml(b):
                differences.append({"file": name, "reason": "snapshot XML"})
        elif a.read_bytes() != b.read_bytes():
            differences.append({"file": name, "reason": "cell graph"})
    svgs = {p.name for p in left.glob("*.svg")}
    other_svgs = {p.name for p in right.glob("*.svg")}
    if svgs != other_svgs:
        differences.append({"svg_file_set": sorted(svgs ^ other_svgs)})
    for name in sorted(svgs & other_svgs):
        if svg_without_runtime(left / name) != svg_without_runtime(right / name):
            differences.append({"file": name, "reason": "SVG content"})
    return {"passed": bool(names) and not differences,
            "files_compared": len(names & other), "matrices_compared": matrices,
            "svgs_compared": len(svgs & other_svgs), "excluded_svg_content": "wall-clock runtime footer",
            "numeric_values_compared": values, "tolerance": 0,
            "excluded_xml_fields": ["created", "last_modified", "current_runtime"],
            "differences": differences}


def cells_at(folder, stem):
    xml = ET.parse(folder / (stem + ".xml")).getroot()
    labels = {node.text: int(node.get("index")) for node in xml.findall(".//labels/label")}
    matrix, = read_mat(folder / (stem + "_cells.mat")).values()
    return float(xml.findtext("metadata/current_time")), labels, matrix


def check_coverage(run_dir):
    """Check completion and the expected hourly saves, independently of equality."""
    schedules = []
    for name in ("cpp", "python"):
        config = ET.parse(run_dir / name / "config/PhysiCell_settings.xml")
        minutes = float(config.findtext("overall/max_time"))
        dt = float(config.findtext("overall/dt_diffusion"))
        interval = float(config.findtext("save/full_data/interval"))
        folder = run_dir / name / "output"
        stems = [p.stem for p in sorted(folder.glob("output*.xml"))]
        expected = [f"output{i:08d}" for i in range(math.floor(minutes / interval) + 1)]
        if stems != expected:
            raise ValueError(f"Incomplete snapshot schedule: {name}")
        for index, stem in enumerate(stems):
            actual = float(ET.parse(folder / (stem + ".xml")).findtext("metadata/current_time"))
            if abs(actual - index * interval) > dt / 2:
                raise ValueError(f"Wrong snapshot time: {name}/{stem}")
        final_time, _, _ = cells_at(folder, "final")
        if not minutes < final_time <= minutes + 1.1 * dt:
            raise ValueError(f"Incomplete or excessive final time: {name}: {final_time}")
        schedules.append((minutes, dt, interval))
    if schedules[0] != schedules[1]:
        raise ValueError("C++ and Python used different run schedules")
    return {"requested_minutes": schedules[0][0], "full_save_interval_minutes": schedules[0][2],
            "scheduled_snapshots": len(expected), "complete": True}


def render(left, right, destination):
    """Draw both saved trajectories using the same geometry, colors and axes."""
    cache = ROOT / "build/matplotlib-cache"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import EllipseCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.animation import FFMpegWriter
    import imageio_ffmpeg

    matplotlib.rcParams["animation.ffmpeg_path"] = imageio_ffmpeg.get_ffmpeg_exe()
    stems = [p.stem for p in sorted(left.glob("output*.xml"))]
    if not stems or stems != [p.stem for p in sorted(right.glob("output*.xml"))]:
        raise ValueError("Missing or different video snapshots")
    destination.mkdir(parents=True, exist_ok=True)
    cmap = LinearSegmentedColormap.from_list("oncoprotein", ["blue", "yellow"])
    norm = Normalize(0, 2)
    # Compute one common extent, large enough to include every cell throughout.
    extent = 300.0
    for folder in (left, right):
        for stem in stems:
            _, labels, data = cells_at(folder, stem)
            p, r = labels["position"], labels["radius"]
            extent = max(extent, float(np.max(np.abs(data[p:p+2]) + data[r])))
    extent = math.ceil((extent + 30) / 100) * 100
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 7.2), layout="constrained")
    for ax, title in zip(axes, ["Original PhysiCell · C++", "PhysiCell Settings + physicellpy · Python"]):
        ax.set(title=title, xlabel="x (µm)", ylabel="y (µm)", aspect="equal",
               xlim=(-extent, extent), ylim=(-extent, extent))
        ax.set_facecolor("#f5f7fa")
    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=axes,
                          location="bottom", fraction=0.04, pad=0.04)
    colorbar.set_label("Oncoprotein in living cells     •     red: apoptotic     orange: necrotic")
    heading = fig.suptitle("", fontsize=16)
    artists = []
    history = []
    writer = FFMpegWriter(fps=8, codec="libx264", extra_args=["-crf", "18", "-pix_fmt", "yuv420p"],
                         metadata={"title": "PhysiCell heterogeneity: C++ and Python comparison"})
    movie = destination / "comparison.mp4"
    with writer.saving(fig, str(movie), dpi=100):
        for frame, stem in enumerate(stems):
            for artist in artists:
                artist.remove()
            artists = []
            for ax, folder in zip(axes, (left, right)):
                minutes, labels, data = cells_at(folder, stem)
                p, r = labels["position"], labels["radius"]
                colors = cmap(norm(data[labels["oncoprotein"]]))
                dead = data[labels["dead"]] > 0.5
                phase = data[labels["current_phase"]]
                colors[dead] = [0.98, 0.54, 0.15, 1]
                colors[dead & (phase == 100)] = [1, 0, 0, 1]
                collection = EllipseCollection(
                    2 * data[r], 2 * data[r], np.zeros(data.shape[1]), units="xy",
                    offsets=data[p:p+2].T, transOffset=ax.transData,
                    facecolors=colors, edgecolors="#303030", linewidths=0.25)
                ax.add_collection(collection)
                artists.extend([collection, ax.text(
                    0.02, 0.98, f"{data.shape[1]:,} cells · {int(dead.sum()):,} dead",
                    transform=ax.transAxes, va="top", fontsize=11)])
            heading.set_text(f"Heterogeneous tumor   |   {minutes / 60:.0f} hours   |   seed 0 · one thread")
            writer.grab_frame()
            if frame == 0:
                fig.savefig(destination / "initial.png", dpi=100)
            if frame == len(stems) - 1:
                fig.savefig(destination / "preview.png", dpi=100)
                for _ in range(16):
                    writer.grab_frame()
            history.append({"minutes": minutes, "cells": int(data.shape[1]), "dead": int(dead.sum())})
    plt.close(fig)
    return {"path": str(movie.relative_to(ROOT)), "frames": len(stems) + 16,
            "simulation_snapshots": len(stems), "fps": 8, "audio": False,
            "common_axis_extent_microns": extent, "population": history}


def run_pair(run_dir, minutes):
    """Run sequentially, in fresh folders, checking both process exit codes."""
    run_dir.mkdir(parents=True, exist_ok=False)
    reference = run_dir / "cpp"
    (reference / "config").mkdir(parents=True)
    (reference / "output").mkdir()
    config = ET.parse(SAMPLE / "config/PhysiCell_settings.xml")
    config.find("overall/max_time").text = str(minutes)
    config.find("parallel/omp_num_threads").text = "1"
    config.write(reference / "config/PhysiCell_settings.xml", encoding="utf-8", xml_declaration=True)
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT / "build/physicellpy")
    commands = [
        ("cpp", [str(ROOT / "build/heterogeneity_cpp"), "config/PhysiCell_settings.xml"], reference),
        ("python", [sys.executable, str(ROOT / "demo.py"), "--run-dir", str(run_dir / "python"),
                    "--minutes", str(minutes)], ROOT),
    ]
    results = {}
    for name, command, cwd in commands:
        print(f"Running {name}: {minutes:g} simulated minutes (log: {run_dir / (name + '.log')})", flush=True)
        start = time.monotonic()
        with (run_dir / (name + ".log")).open("w") as log:
            result = subprocess.run(command, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
        results[name] = {"exit_code": result.returncode, "wall_seconds": time.monotonic() - start}
        (run_dir / "processes.json").write_text(json.dumps(results, indent=2) + "\n")
        if result.returncode:
            raise RuntimeError(f"{name} exited {result.returncode}; see {run_dir / (name + '.log')}")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minutes", type=float, default=4320)
    parser.add_argument("--run-dir", type=Path, default=ROOT / "runs/comparison")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--media-dir", type=Path, default=ROOT / "media")
    parser.add_argument("--existing", action="store_true", help="Compare completed runs without rerunning")
    parser.add_argument("--no-video", action="store_true")
    args = parser.parse_args()
    if not math.isfinite(args.minutes) or args.minutes <= 0:
        parser.error("--minutes must be finite and positive")
    run_dir = args.run_dir.resolve()
    if args.existing:
        processes = json.loads((run_dir / "processes.json").read_text())
        if set(processes) != {"cpp", "python"} or any(p["exit_code"] != 0 for p in processes.values()):
            raise RuntimeError("Both runs must have completed successfully")
    else:
        processes = run_pair(run_dir, args.minutes)
    left, right = run_dir / "cpp/output", run_dir / "python/output"
    coverage = check_coverage(run_dir)
    result = compare(left, right)
    result.update({"coverage": coverage, "processes": processes, "python_version": platform.python_version(),
                   "platform": platform.platform(),
                   "physicell_settings": importlib.metadata.version("physicell-settings"),
                   "physicellpy_source_commit": subprocess.check_output(
                       ["git", "rev-parse", "HEAD"], cwd=SOURCE, text=True).strip(),
                   "binding_patch_sha256": hashlib.sha256((ROOT / "normal-random.patch").read_bytes()).hexdigest()})
    result["input_config_sha256"] = {
        name: hashlib.sha256((run_dir / name / "config/PhysiCell_settings.xml").read_bytes()).hexdigest()
        for name in ("cpp", "python")}
    result["native_executable_sha256"] = hashlib.sha256(
        (ROOT / "build/heterogeneity_cpp").read_bytes()).hexdigest()
    for name, folder in (("cpp", left), ("python", right)):
        initial_time, _, initial = cells_at(folder, "initial")
        final_time, _, final = cells_at(folder, "final")
        result[name] = {"initial_time_minutes": initial_time, "final_time_minutes": final_time,
                        "initial_cells": initial.shape[1], "final_cells": final.shape[1]}
    if not args.no_video and result["passed"]:
        result["video"] = render(left, right, args.media_dir.resolve())
    args.results_dir.mkdir(parents=True, exist_ok=True)
    (args.results_dir / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: value for key, value in result.items() if key != "video"}, indent=2))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
