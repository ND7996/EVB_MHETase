#!/usr/bin/env python3
"""Plot profile CSVs as SVG using only Python's standard library."""
import argparse
import csv
import html
import math
from pathlib import Path


def plot(profile_dir, destination, *, title="Water EVB profile — software demonstration", allow_empty=False):
    curves = []
    for path in sorted(profile_dir.glob('replica_*/evb_profile.csv')):
        with path.open() as handle:
            rows = list(csv.DictReader(handle))
        points = []
        for row in rows:
            x = float(row['gap_center'])
            raw = row['evb_ground_free_energy'].strip()
            y = float(raw) if raw else None
            points.append((x, y if y is not None and math.isfinite(y) else None))
        finite = [y for _, y in points if y is not None]
        if finite:
            baseline = min(finite)
            curves.append((path.parent.name, [(x, None if y is None else y-baseline) for x, y in points]))
    if not curves:
        if not allow_empty:
            raise ValueError(f'No finite profile data in {profile_dir}')
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text('<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="200">'
            '<rect width="100%" height="100%" fill="white"/>'
            f'<text x="25" y="60" font-family="sans-serif" font-size="20">{html.escape(title)}</text>'
            '<text x="25" y="110" font-family="sans-serif" font-size="16">No resolved bins: a free-energy curve cannot be estimated from these samples.</text></svg>')
        print(f'Saved diagnostic image without a curve: {destination}')
        return
    xs = [x for _, points in curves for x, _ in points]
    ys = [y for _, points in curves for _, y in points if y is not None]
    # Symmetric display limits expose the physical zero without moving any samples.
    radius = max(abs(min(xs)), abs(max(xs)), 1.0)
    xmin, xmax = -radius, radius
    ymax = max(max(ys)*1.1, 1.0)
    xmax = max(xmax, xmin+1)
    width, height = 1000, 650
    left, top, pw, ph = 100, 70, 820, 460
    def xy(x, y):
        return left+(x-xmin)/(xmax-xmin)*pw, top+ph-y/ymax*ph
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="sans-serif" font-size="15" fill="#222">',
           f'<text x="500" y="30" text-anchor="middle">{html.escape(title)}</text>']
    for i in range(5):
        x = xmin+(xmax-xmin)*i/4
        px, _ = xy(x, 0)
        label = '0' if i == 2 else f'{x:.1f}'
        svg += [f'<path d="M {px:.2f} {top} v {ph}" stroke="#eee"/>',
                f'<text data-axis="x" data-value="{x:g}" x="{px:.2f}" y="555" text-anchor="middle">{label}</text>']
    for i in range(6):
        y = ymax*i/5
        _, py = xy(xmin, y)
        svg += [f'<path d="M {left} {py:.2f} h {pw}" stroke="#eee"/>',
                f'<text x="85" y="{py+5:.2f}" text-anchor="end">{y:.1f}</text>']
    zero_x, _ = xy(0, 0)
    svg += [f'<path id="energy-gap-zero" d="M {zero_x:.2f} {top} v {ph}" stroke="#666" stroke-dasharray="6 5"/>',
            f'<text x="{zero_x:.2f}" y="58" text-anchor="middle" font-size="12">gap = 0</text>']
    svg.append(f'<path d="M {left} {top} v {ph} h {pw}" fill="none" stroke="#222"/>')
    colors = ['#1769aa', '#e66b00', '#16833a', '#943fac']
    for i, (name, points) in enumerate(curves):
        color = colors[i % len(colors)]
        segment = []
        for x, y in points+[(0, None)]:
            if y is None:
                if segment:
                    svg.append(f'<polyline points="{" ".join(segment)}" fill="none" stroke="{color}" stroke-width="2"/>')
                    segment = []
                continue
            px, py = xy(x, y)
            segment.append(f'{px:.2f},{py:.2f}')
            svg.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="2.5" fill="{color}"/>')
        svg.append(f'<text x="{left+15}" y="{top+25+i*22}" fill="{color}">{html.escape(name)}</text>')
    svg += ['<text x="510" y="600" text-anchor="middle">Energy-gap coordinate (kcal/mol)</text>',
            '<text x="25" y="300" text-anchor="middle" transform="rotate(-90 25 300)">Free energy above each profile minimum (kcal/mol)</text>',
            '<text x="500" y="635" text-anchor="middle" font-size="12">Missing bins remain gaps. Each replica has its own zero; this is not a reactant-referenced barrier plot.</text>',
            '</g></svg>']
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text('\n'.join(svg)+'\n')
    print(f'Saved {destination}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile-dir', type=Path, default=Path('outputs/profile'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    plot(args.profile_dir, args.output or args.profile_dir/'evb_profile.svg')
