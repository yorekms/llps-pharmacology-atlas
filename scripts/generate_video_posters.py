#!/usr/bin/env python3
"""Extract crisp 960x540 JPEG poster thumbnails for every study MP4 video (CPU-only)."""

from pathlib import Path
import cv2
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
STUDIES_DIR = ROOT / "studies"
POSTERS_DIR = ROOT / "assets" / "posters"
POSTERS_DIR.mkdir(parents=True, exist_ok=True)


def pick_best_frame(cap: cv2.VideoCapture):
    n_frames = int(cap.get(cv2.CAP_PROP_FRAME_COUNT) or 0)
    if n_frames <= 0:
        ok, fr = cap.read()
        return fr if ok else None

    # Sample 4 candidate positions avoiding black fade-ins/outros; prefer rich mid-video frames
    candidates = [int(n_frames * f) for f in (0.38, 0.25, 0.52, 0.15)]
    best_fr = None
    best_score = -1.0
    for idx in candidates:
        cap.set(cv2.CAP_PROP_POS_FRAMES, max(0, min(n_frames - 1, idx)))
        ok, fr = cap.read()
        if not ok or fr is None:
            continue
        gray = cv2.cvtColor(fr, cv2.COLOR_BGR2GRAY)
        # Edge energy + contrast distinguishes full scientific panels from title/blank frames
        edges = cv2.Laplacian(gray, cv2.CV_64F).var()
        std = float(np.std(gray))
        score = std * 10.0 + min(edges, 3000.0)
        if score > best_score:
            best_score = score
            best_fr = fr
    return best_fr


def main():
    mp4s = sorted(STUDIES_DIR.glob("*/videos/*.mp4"))
    total_kb = 0.0
    for vp in mp4s:
        slug = vp.parent.parent.name
        out_name = f"{slug}__{vp.stem}.jpg"
        out_path = POSTERS_DIR / out_name
        cap = cv2.VideoCapture(str(vp))
        fr = pick_best_frame(cap)
        cap.release()
        if fr is None:
            print(f"[WARN] Could not decode {vp}")
            continue
        h, w = fr.shape[:2]
        tw = 960
        th = max(2, int(round(h * (tw / float(w)))))
        resized = cv2.resize(fr, (tw, th), interpolation=cv2.INTER_AREA)
        cv2.imwrite(str(out_path), resized, [int(cv2.IMWRITE_JPEG_QUALITY), 84])
        kb = out_path.stat().st_size / 1024.0
        total_kb += kb
        print(f"  [OK] {out_name} ({tw}x{th}, {kb:.1f} KB)")
    print(f"Extracted {len(mp4s)} poster thumbnails ({total_kb/1024.0:.2f} MB total) -> {POSTERS_DIR}")


if __name__ == "__main__":
    main()
