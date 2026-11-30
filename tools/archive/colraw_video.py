"""
Turn .colraw recordings into MP4 videos (one frame per rotation) so they
can be played and inspected. Known analysis results are drawn on top as
circles + labels, so the tracking / AIS matching can be checked by eye.

    cd ~/lotusim_ws/radar_lab
    python3 tools/colraw_video.py                 # every .colraw in ../coleraw_recordings
    python3 tools/colraw_video.py FILE.colraw     # one file (or a folder)

Options
    --out DIR          output folder (default results/videos)
    --beside           write each video next to its .colraw instead
    --speed X          playback speed vs real time (default 2)
    --range-max M      zoom: show only the inner M metres
    --max-rotations N  stop after N rotations (quick test)
    --overlay FILE     extra marks: JSON list of {rotation, range_m,
                       bearing_deg, label?, colour?, radius_m?} or a dict
                       {name: [same]} (windfarm tracks.json style)
    --force            redo videos that already exist
    --size PX          PPI size in pixels (default 900)

Output per recording: <name>.mp4 and <name>_first.png (first frame).
Built-in overlays (if the result files exist):
    fog       results/archive/fog/track.json          support ship track (green)
    windfarm  results/archive/windfarm/tracks.json    5 tower tracks (cyan)
    harbour   results/archive/harbour_cog/matches.csv AIS predicted positions (red),
              with the measured radar peak in the label
Needs ffmpeg (sudo apt install ffmpeg); falls back to OpenCV, then to a
folder of PNG frames.
"""

import argparse
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # tools/ (archived script)
import csv
import datetime as dt
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

TOOLS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TOOLS)
import colraw  # noqa: E402
import ppi_render as R  # noqa: E402

LAB = os.path.dirname(TOOLS)
RECORDINGS = os.path.join(LAB, "..", "coleraw_recordings")
RESULTS = os.path.join(LAB, "results")

GREEN, CYAN, RED, YELLOW = (60, 255, 120), (80, 220, 255), (255, 70, 70), (255, 230, 60)
CRF = 23                      # ffmpeg quality (higher = smaller file)
HARBOUR_AZ_OFFSET_DEG = 4.5   # radar azimuth 0 vs bow (GPS COG fit)


# ----------------------------------------------------------------- overlays

def _by_rotation(marks):
    table = {}
    for m in marks:
        table.setdefault(int(m["rotation"]), []).append(m)
    return table


def load_overlay(path, colour=YELLOW, label=None):
    data = json.load(open(path))
    stem = label or os.path.splitext(os.path.basename(path))[0]
    marks = []
    groups = data.items() if isinstance(data, dict) else [(stem, data)]
    for name, points in groups:
        for p in points:
            m = dict(p)
            m.setdefault("label", name)
            m.setdefault("group", name)
            m.setdefault("colour", colour)
            if "peak_db" in p and "note" not in p:
                m["note"] = f"peak {p['peak_db']:.0f} dB"
            marks.append(m)
    return marks


def builtin_overlays(recording):
    name = os.path.basename(recording).lower()
    marks = []
    fog = os.path.join(RESULTS, "fog", "track.json")
    wind = os.path.join(RESULTS, "windfarm", "tracks.json")
    harbour = os.path.join(RESULTS, "harbour_cog", "matches.csv")
    if name.startswith("fog-detection") and os.path.exists(fog):
        marks += load_overlay(fog, GREEN, "support ship (AIS 235008177)")
    if name.startswith("run1-backside") and os.path.exists(wind):
        marks += load_overlay(wind, CYAN)
    if name.startswith("exit-transit") and os.path.exists(harbour):
        for row in csv.DictReader(open(harbour)):
            label = row["name"].strip() or row["mmsi"]
            marks.append({
                "rotation": int(row["rotation"]),
                "range_m": float(row["ais_range_m"]),
                "bearing_deg": (float(row["ais_bearing_deg"]) - HARBOUR_AZ_OFFSET_DEG) % 360,
                "label": label, "group": "AIS predicted position", "colour": RED,
                "radius_m": 30.0,
                "note": f"radar peak {float(row['peak_db']):.0f} dB @ {float(row['radar_range_m']):.0f} m",
            })
    return marks


# ------------------------------------------------------------------ writers

class Writer:
    def __init__(self, path, width, height, fps):
        self.path, self.fps, self.kind = path, fps, None
        self.count = 0
        if shutil.which("ffmpeg"):
            self.proc = subprocess.Popen(
                ["ffmpeg", "-loglevel", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24",
                 "-s", f"{width}x{height}", "-r", f"{fps:.3f}", "-i", "-",
                 "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", str(CRF),
                 "-preset", "veryfast", path], stdin=subprocess.PIPE)
            self.kind = "ffmpeg"
            return
        try:
            import cv2
            self.cv2 = cv2
            self.video = cv2.VideoWriter(path, cv2.VideoWriter_fourcc(*"mp4v"), fps,
                                         (width, height))
            if self.video.isOpened():
                self.kind = "opencv"
                return
        except Exception:
            pass
        self.folder = os.path.splitext(path)[0] + "_frames"
        os.makedirs(self.folder, exist_ok=True)
        self.kind = "png"
        print("  no ffmpeg/OpenCV: writing PNG frames to", self.folder)

    def write(self, rgb):
        if self.kind == "ffmpeg":
            self.proc.stdin.write(np.ascontiguousarray(rgb).tobytes())
        elif self.kind == "opencv":
            self.video.write(rgb[:, :, ::-1].copy())
        else:
            R.save_png(rgb, os.path.join(self.folder, f"{self.count:05d}.png"))
        self.count += 1

    def close(self):
        if self.kind == "ffmpeg":
            self.proc.stdin.close()
            self.proc.wait()
        elif self.kind == "opencv":
            self.video.release()


# -------------------------------------------------------------------- main

def find_recordings(paths):
    found = []
    for p in paths or [RECORDINGS]:
        if os.path.isdir(p):
            for root, _, files in os.walk(p):
                found += [os.path.join(root, f) for f in files if f.endswith(".colraw")]
        elif p.endswith(".colraw"):
            found.append(p)
    return sorted(found)


def video_name(path):
    folder = os.path.basename(os.path.dirname(path)).strip()
    clean = "".join(c if c.isalnum() or c in "-_" else "_" for c in folder)
    return f"{clean}__{os.path.splitext(os.path.basename(path))[0]}"


def make_video(path, args, extra):
    name = video_name(path)
    folder = os.path.dirname(os.path.abspath(path)) if args.beside else args.out
    out = os.path.join(folder, name + ".mp4")
    if os.path.exists(out) and not args.force:
        print(f"skip (exists): {out}")
        return
    marks = _by_rotation(builtin_overlays(path) + extra)
    print(f"{os.path.relpath(path, LAB)}\n  -> {out}"
          f"{'  (' + str(sum(map(len, marks.values()))) + ' marks)' if marks else ''}")
    writer = None
    started = time.time()
    first_time = None
    for k, (cfg, t, image, filled) in enumerate(colraw.rotations(path)):
        if args.max_rotations and k >= args.max_rotations:
            break
        first_time = first_time if first_time is not None else t
        stamp = dt.datetime.fromtimestamp(t, dt.timezone.utc)
        rgb = R.render(image, filled, cfg, marks=marks.get(k, ()),
                       title=f"rotation {k}\n{stamp:%Y-%m-%d %H:%M:%S} UTC",
                       subtitle=f"t = {t - first_time:7.1f} s\n{name[:34]}",
                       range_max=args.range_max, size=args.size)
        if writer is None:
            fps = max(1.0, cfg.rotation_hz * args.speed)
            writer = Writer(out, rgb.shape[1], rgb.shape[0], fps)
            R.save_png(rgb, os.path.join(folder, name + "_first.png"))
        writer.write(rgb)
        if k % 100 == 0 and k:
            print(f"  {k} rotations, {time.time() - started:.0f} s")
    if writer is None:
        print("  no complete rotations found")
        return
    writer.close()
    print(f"  done: {writer.count} frames at {writer.fps:.1f} fps ({writer.kind}), "
          f"{time.time() - started:.0f} s")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("paths", nargs="*")
    parser.add_argument("--out", default=os.path.join(RESULTS, "videos"))
    parser.add_argument("--beside", action="store_true")
    parser.add_argument("--crf", type=int, default=23)
    parser.add_argument("--speed", type=float, default=2.0)
    parser.add_argument("--range-max", type=float, default=None)
    parser.add_argument("--max-rotations", type=int, default=0)
    parser.add_argument("--overlay", action="append", default=[])
    parser.add_argument("--size", type=int, default=900)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    global CRF
    CRF = args.crf
    os.makedirs(args.out, exist_ok=True)
    extra = [m for f in args.overlay for m in load_overlay(f)]
    files = find_recordings(args.paths)
    print(f"{len(files)} recording(s)")
    for f in files:
        try:
            make_video(f, args, extra)
        except Exception as error:  # keep going with the other files
            print(f"  FAILED: {error}")


if __name__ == "__main__":
    main()
