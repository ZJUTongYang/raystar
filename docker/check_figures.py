#!/usr/bin/env python3
"""Compare the paths of Ray* with the red paths in the authors' figures.

usage: check_figures.py <paths.csv> <figure folder> <output folder>

The figures (arXiv:2207.13604, Fig. 15) show the 600 x 600 map at 1125 pixels. They were
made with another algorithm of the authors, so a difference is not an error of Ray*.
Exit code: 0 all panels within the limit, 3 not all.
"""
import csv
import pathlib
import sys

import numpy as np
from PIL import Image, ImageDraw

SIZE = 600
LIMIT_CELLS = 5.0
SHARE = 0.95
PANELS = [((467, 299), 1, '617_499/1snpp_617.png'), ((467, 299), 2, '617_499/2snpp_617.png'),
          ((467, 299), 3, '617_499/3snpp_617.png'), ((320, 463), 1, '470_663/1snpp_470.png'),
          ((320, 463), 2, '470_663/2snpp_470.png'), ((320, 463), 3, '470_663/3snpp_470.png')]


def nearest(a, b):
    """Distance from every point of a to the nearest point of b."""
    return np.array([np.sqrt(((b - p) ** 2).sum(axis=1).min()) for p in a])


def sample(polyline):
    """Return points every half cell along a polyline."""
    points = []
    for p, q in zip(polyline[:-1], polyline[1:]):
        n = max(2, int(np.ceil(2 * np.linalg.norm(q - p))))
        points.append(p + (q - p) * np.linspace(0, 1, n)[:, None])
    return np.concatenate(points)


def main():
    folder, out = pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
    paths = {}
    with open(sys.argv[1], encoding='utf-8') as stream:
        for row in csv.DictReader(stream):
            key = (int(row['goal_x']), int(row['goal_y'])), int(row['K'])
            points = np.array(row['points'].split(), dtype=float).reshape(-1, 2)
            paths.setdefault(key, []).append(points)
    good = True
    for goal, k, name in PANELS:
        image = Image.open(folder / name).convert('RGB')
        scale = image.width / SIZE
        rgb = np.array(image).astype(int)
        red = (rgb[..., 0] > 180) & (rgb[..., 1] < 130) & (rgb[..., 2] < 130)
        rows, columns = np.nonzero(red)
        figure = np.stack([(columns + 0.5) / scale, SIZE - (rows + 0.5) / scale], axis=1)
        if (goal, k) not in paths:
            print(f'[C] goal {goal} K={k}: no paths')
            good = False
            continue
        ours = np.concatenate([sample(p) for p in paths[goal, k]])
        d_ours, d_figure = nearest(ours, figure), nearest(figure, ours)
        a, b = (d_ours <= LIMIT_CELLS).mean(), (d_figure <= LIMIT_CELLS).mean()
        good = good and a >= SHARE and b >= SHARE
        print(f'[C] goal {goal} K={k}: {100 * a:.1f} % of our path points and {100 * b:.1f} % of '
              f'{len(figure)} red pixels within {LIMIT_CELLS:.0f} cells; '
              f'maximum {d_ours.max():.1f} and {d_figure.max():.1f} cells')
        draw = ImageDraw.Draw(image)
        for p in paths[goal, k]:
            draw.line([(x * scale, (SIZE - y) * scale) for x, y in p], fill=(0, 0, 255), width=3)
        image.save(out / f'figure_{goal[0]}_{goal[1]}_K{k}.png')
    print(f'[C] figures: {"met" if good else "not met"}')
    return 0 if good else 3


if __name__ == '__main__':
    sys.exit(main())
