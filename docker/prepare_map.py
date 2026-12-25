#!/usr/bin/env python3
"""Inflate the authors' grid map by the robot radius and write a Nav2/ROS map.

usage: prepare_map.py <simu.png> <output folder> [radius in cells]
"""
import pathlib
import sys

import numpy as np
from PIL import Image


def inflate(occupied, radius):
    """Mark every cell whose centre is within `radius` cells of an obstacle cell."""
    height, width = occupied.shape
    result = np.zeros_like(occupied)
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            if dx * dx + dy * dy > radius * radius:
                continue
            result[max(0, dy):height + min(0, dy), max(0, dx):width + min(0, dx)] |= \
                occupied[max(0, -dy):height + min(0, -dy), max(0, -dx):width + min(0, -dx)]
    return result


def main():
    source, folder = sys.argv[1], pathlib.Path(sys.argv[2])
    radius = int(sys.argv[3]) if len(sys.argv) > 3 else 4  # 0.8 m at 0.2 m per cell
    occupied = np.array(Image.open(source).convert('L')) < 128
    inflated = inflate(occupied, radius)
    Image.fromarray(np.where(inflated, 0, 254).astype(np.uint8)).save(folder / 'rvrl.pgm')
    (folder / 'rvrl.yaml').write_text(
        'image: rvrl.pgm\nmode: trinary\nresolution: 0.2\norigin: [0.0, 0.0, 0.0]\n'
        'negate: 0\noccupied_thresh: 0.65\nfree_thresh: 0.196\n')
    print(f'map {occupied.shape[1]}x{occupied.shape[0]}: {occupied.sum()} occupied cells, '
          f'{inflated.sum()} after inflation by {radius} cells')


if __name__ == '__main__':
    main()
