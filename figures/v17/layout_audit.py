# =====================================================================================================
# layout_audit.py - finds layout collisions in a laid-out matplotlib figure (used as check A2)
#
#   L1  a legend box that covers data (curves, markers, error bars, pores, reference lines)
#   L2  a text inside a panel that touches data, a pore outline or a reference line
#   L3  two texts that overlap (tick labels, axis labels, legend entries, annotations)
#   L4  a text that straddles the frame of its panel (half inside, half outside)
#   L5  a text or legend that leaves the figure page
#   Colour maps (fields) are not obstacles: labels written on a map are checked against the pores and
#   lines drawn on it, not against the colours. Everything is measured in the drawn figure (display
#   coordinates, after the layout engine has run), with a margin of PAD points.
# =====================================================================================================
import numpy as np

PAD = 0.6                                   # clearance in points required between a text and anything


def _drawn_ticklabels(ax):
    out = []
    for axis in (ax.xaxis, ax.yaxis):
        for tk in axis._update_ticks():
            for lab in (tk.label1, tk.label2):
                if lab.get_visible() and lab.get_text().strip():
                    out.append(lab)
    return out


def _grow(bb, d):
    from matplotlib.transforms import Bbox
    return Bbox.from_extents(bb.x0 - d, bb.y0 - d, bb.x1 + d, bb.y1 + d)


def _overlap(a, b):
    return a.x0 < b.x1 and b.x0 < a.x1 and a.y0 < b.y1 and b.y0 < a.y1


def _segments(xy, good=None):
    """Segments (N x 2 x 2) of a polyline; a NaN (or good=False) breaks it."""
    xy = np.asarray(xy, float)
    if good is None:
        good = np.all(np.isfinite(xy), axis=1)
    ok = good[:-1] & good[1:]
    return np.stack([xy[:-1][ok], xy[1:][ok]], axis=1) if len(xy) > 1 else np.zeros((0, 2, 2))


def _seg_hits(segs, bb):
    """True if any segment meets the box (exact; endpoints inside or a crossing of one of its edges)."""
    if len(segs) == 0:
        return False
    p, q = segs[:, 0], segs[:, 1]
    inside = lambda a: (a[:, 0] >= bb.x0) & (a[:, 0] <= bb.x1) & (a[:, 1] >= bb.y0) & (a[:, 1] <= bb.y1)  # noqa: E731
    if np.any(inside(p) | inside(q)):
        return True
    keep = ~((np.maximum(p[:, 0], q[:, 0]) < bb.x0) | (np.minimum(p[:, 0], q[:, 0]) > bb.x1) |
             (np.maximum(p[:, 1], q[:, 1]) < bb.y0) | (np.minimum(p[:, 1], q[:, 1]) > bb.y1))
    p, q = p[keep], q[keep]
    if len(p) == 0:
        return False
    corners = np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]])
    cr = lambda o, a, b: (a[..., 0] - o[..., 0]) * (b[..., 1] - o[..., 1]) - (a[..., 1] - o[..., 1]) * (b[..., 0] - o[..., 0])  # noqa: E731
    for k in range(4):
        c, d = corners[k], corners[(k + 1) % 4]
        d1, d2 = cr(c, d, p), cr(c, d, q)
        d3 = cr(p, q, np.broadcast_to(c, p.shape))
        d4 = cr(p, q, np.broadcast_to(d, p.shape))
        if np.any((d1 * d2 <= 0) & (d3 * d4 <= 0)):
            return True
    return False


def _obstacles(ax, dpi):
    """Data drawn in one panel, as (kind, label, path-or-points, radius in display units)."""
    import matplotlib.collections as mcoll
    import matplotlib.patches as mpatches
    from matplotlib.path import Path
    obs = []
    for ln in ax.lines:
        if not ln.get_visible():
            continue
        raw = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
        good = np.all(np.isfinite(raw), axis=1)
        xy = raw[good]
        if len(xy) == 0:
            continue
        lab = ln.get_label() if not str(ln.get_label()).startswith('_') else 'line'
        if ln.get_linestyle() not in ('None', 'none', '', ' ') and ln.get_linewidth() > 0 and len(xy) > 1:
            obs.append(('curve', lab, _segments(raw, good), ln.get_linewidth() * dpi / 72 / 2))
        m = ln.get_marker()
        if m not in (None, 'None', 'none', '', ' '):
            obs.append(('markers', lab, xy, ln.get_markersize() * dpi / 72 / 2))
    for c in ax.collections:
        if not c.get_visible() or c.get_array() is not None:      # colour maps are not obstacles
            continue
        if isinstance(c, mcoll.LineCollection):
            for seg in c.get_segments():
                seg = np.asarray(seg, float)
                if len(seg) > 1:
                    obs.append(('curve', 'segments', _segments(c.get_transform().transform(seg)), 1.0))
        elif isinstance(c, mcoll.PathCollection):
            offs = c.get_offset_transform().transform(c.get_offsets())
            s = c.get_sizes()
            obs.append(('markers', 'scatter', offs, (np.sqrt(s.max()) if len(s) else 4) * dpi / 72 / 2))
    for p in ax.patches:
        if not p.get_visible() or p.get_gid() == 'frame':
            continue
        if isinstance(p, (mpatches.Circle, mpatches.Ellipse, mpatches.Polygon, mpatches.FancyArrowPatch,
                          mpatches.PathPatch, mpatches.Wedge)):
            try:
                path = p.get_transform().transform_path(p.get_path())
                polys = path.to_polygons(closed_only=False)
            except Exception:                                        # noqa: BLE001
                continue
            segs = [_segments(pl) for pl in polys if len(pl) > 1]
            if segs:
                obs.append(('outline', type(p).__name__, np.concatenate(segs), 1.0))
    return obs


def _hits(bb, ob, axbb):
    kind, lab, geo, r = ob
    clip = bb if axbb is None else _clip(bb, axbb)
    if clip is None:
        return False
    if kind == 'markers':
        g = _grow(clip, r)
        return bool(np.any((geo[:, 0] > g.x0) & (geo[:, 0] < g.x1) & (geo[:, 1] > g.y0) & (geo[:, 1] < g.y1)))
    return _seg_hits(geo, _grow(clip, r))


def _clip(a, b):
    from matplotlib.transforms import Bbox
    x0, y0, x1, y1 = max(a.x0, b.x0), max(a.y0, b.y0), min(a.x1, b.x1), min(a.y1, b.y1)
    return Bbox.from_extents(x0, y0, x1, y1) if x0 < x1 and y0 < y1 else None


def audit(fig, allow=()):
    """Return a list of problem strings for a figure (after fig.canvas.draw()).  allow: substrings of
    problems that were reviewed and accepted (they are reported as 'accepted')."""
    import matplotlib.text as mtext
    fig.canvas.draw()
    rnd = fig.canvas.get_renderer()
    dpi = fig.dpi
    pad = PAD * dpi / 72
    figbb = fig.bbox
    probs = []
    texts, owner = [], {}
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        if ax.axison:                                   # an axis turned off draws no ticks or axis labels
            for t in _drawn_ticklabels(ax):
                texts.append(t)
                owner[id(t)] = ('tick', ax)
        for t in ((ax.xaxis.label, ax.yaxis.label) if ax.axison else ()) + (ax.title, ax._left_title, ax._right_title):
            if t.get_visible() and t.get_text().strip():
                texts.append(t)
                owner[id(t)] = ('label', ax)
        for t in ax.texts:
            if t.get_visible() and t.get_text().strip():
                texts.append(t)
                owner[id(t)] = ('text', ax)
    legends = [ax.get_legend() for ax in fig.axes if ax.get_legend() is not None] + list(fig.legends)
    for lg in legends:
        for t in lg.get_texts() + [lg.get_title()]:
            if t.get_visible() and t.get_text().strip():
                texts.append(t)
                owner[id(t)] = ('legend', lg)
    for t in fig.texts:
        if t.get_visible() and t.get_text().strip():
            texts.append(t)
            owner[id(t)] = ('figtext', None)
    name = lambda t: repr(t.get_text()[:22])                         # noqa: E731
    bbs = {id(t): t.get_window_extent(rnd) for t in texts}
    obs = {id(ax): _obstacles(ax, dpi) for ax in fig.axes}
    # L1 legend boxes over data of their own panel (or of any panel they cover)
    for lg in legends:
        lbb = lg._legend_box.get_window_extent(rnd)          # drawn content (handles, labels, title)
        for ax in fig.axes:
            axbb = ax.get_window_extent(rnd)
            if not _overlap(lbb, axbb):
                continue
            for ob in obs[id(ax)]:
                if _hits(lbb, ob, axbb):
                    probs.append(f'L1 legend {name(lg.get_texts()[0]) if lg.get_texts() else ""} covers '
                                 f'{ob[0]} {ob[1]!r}')
        if not (figbb.x0 <= lbb.x0 and lbb.x1 <= figbb.x1 and figbb.y0 <= lbb.y0 and lbb.y1 <= figbb.y1):
            probs.append('L5 legend outside the page')
    # L2 texts inside panels touching data; L4 straddling the frame
    for t in texts:
        kind, ax = owner[id(t)]
        if kind != 'text':
            continue
        bb = _grow(bbs[id(t)], pad)
        axbb = ax.get_window_extent(rnd)
        inside = _clip(bbs[id(t)], axbb)
        if inside is not None:
            for ob in obs[id(ax)]:
                if _hits(bb, ob, axbb):
                    probs.append(f'L2 text {name(t)} touches {ob[0]} {ob[1]!r}')
            full = bbs[id(t)]
            tol = 1.5 * dpi / 72                         # a crossing counts if >= 1.5 pt lies on each side
            frame = ax.axison and any(s.get_visible() for s in ax.spines.values())
            out_w, out_h = full.width - inside.width, full.height - inside.height
            if frame and ((out_w > tol and inside.width > tol) or (out_h > tol and inside.height > tol)):
                probs.append(f'L4 text {name(t)} crosses the panel frame')
    # L3 text against text (and against legend boxes)
    for i, a in enumerate(texts):
        for b in texts[i + 1:]:
            if owner[id(a)][0] == 'legend' and owner[id(a)] == owner[id(b)]:
                continue
            if _overlap(_grow(bbs[id(a)], pad / 2), bbs[id(b)]):
                probs.append(f'L3 {name(a)} overlaps {name(b)}')
    for lg in legends:
        lbb = lg._legend_box.get_window_extent(rnd)
        for t in texts:
            if owner[id(t)] == ('legend', lg):
                continue
            if _overlap(lbb, bbs[id(t)]):
                probs.append(f'L3 legend box overlaps text {name(t)}')
    # L5 texts leaving the page
    for t in texts:
        b = bbs[id(t)]
        if b.x0 < figbb.x0 - 0.5 or b.x1 > figbb.x1 + 0.5 or b.y0 < figbb.y0 - 0.5 or b.y1 > figbb.y1 + 0.5:
            probs.append(f'L5 text {name(t)} leaves the page')
    uniq = sorted(set(probs))
    acc = [p for p in uniq if any(a in p for a in allow)]
    return [p for p in uniq if p not in acc], acc
