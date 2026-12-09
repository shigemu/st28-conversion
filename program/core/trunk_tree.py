"""Contact-only rectilinear trees on the PARDS symbolic grid."""
from collections import defaultdict
from fractions import Fraction
from statistics import median

from grid_policy import FORBIDDEN_HORIZONTAL_ROWS
from row_geometry import DRC_NM, Geometry, gap


def _foreign_gate_pads(component, placed, geom):
    """このネットに属さないゲート接点の M1 パッド。行 4 / 5 を塞ぐ唯一の理由。"""
    mine = set()
    for cid in component['contacts']:
        obj = placed.get(cid)
        if obj is not None:
            mine.add(obj['id'])
    pads = []
    for obj in placed.values():
        if obj.get('role') != 'gate_contact' or obj['id'] in mine:
            continue
        col, row = (Fraction(str(v)) for v in obj['coordinates'][:2])
        pad = geom.pad(obj.get('symbol') or 'PLCONTV', col, row)
        if pad is not None:
            pads.append(pad)
    return pads


def _mid_rows_for_span(rows, x_lo, x_hi, pads, geom, floor):
    """行 4 / 5 は、その x 範囲に別ネットのゲートパッドが無ければ使える。"""
    out = []
    for r in rows:
        if Fraction(str(r)) in FORBIDDEN_HORIZONTAL_ROWS and pads:
            wire = geom.h_wire(x_lo, x_hi, r)
            if any(gap(wire, p) < floor for p in pads):
                continue
        out.append(r)
    return out


def trunk_plan(component, placed, metal, cmap, x_min=None, *, grid_policy=None):
    """Use source horizontal runs only to estimate preferred corridor heights."""
    columns = defaultdict(dict)
    for cid in component['contacts']:
        obj = placed.get(cid)
        if obj is not None and obj['role'] in ('gate_contact', 'signal_diff'):
            x, y = (Fraction(str(v)) for v in obj['coordinates'][:2])
            columns[x][obj['id']] = (y, cid)
    pieces = [dict(x=x, rows=[y for y, _ in contacts.values()],
                   ids=[cid for _, cid in contacts.values()])
              for x, contacts in sorted(columns.items())]
    if len(pieces) < 2:
        return dict(pieces=pieces, ties=[], error=None)
    column_aware = bool(getattr(grid_policy, 'column_aware_mid_rows', False))
    extra = tuple(getattr(grid_policy, 'extra_rows', ()) or ())
    geom = Geometry()
    floor = DRC_NM
    pads = _foreign_gate_pads(component, placed, geom) if column_aware else []
    # metal_y に無い行(5.5 など)も中間チャネルの正規トラックとして扱う。
    metal = sorted({Fraction(str(r)) for r in metal} | {Fraction(str(r)) for r in extra})
    if not column_aware:
        metal = [r for r in metal if r not in FORBIDDEN_HORIZONTAL_ROWS]
    if not metal:
        return dict(pieces=pieces, ties=[], error='M1 horizontal row set is empty')
    runs = []
    for seg in (component.get('centerline_graph') or {}).get('segments', []):
        for p, q in zip(seg['points_dbu'], seg['points_dbu'][1:]):
            if p[1] == q[1] and p[0] != q[0]:
                runs.append((float(cmap.xy(p)[1]), abs(q[0] - p[0])))
    runs.sort()

    def mean(band):
        return sum(y * length for y, length in band) / sum(length for _, length in band)

    indices = list(range(len(pieces)))
    contact_rows = {y for p in pieces for y in p['rows']}
    by_col = [(min(p['rows']), max(p['rows'])) for p in pieces]

    def extension(i, row):
        lo, hi = by_col[i]
        return float(max(lo - row, row - hi, 0))

    def rank(target, cols):
        return sorted(metal, key=lambda r: (sum(extension(i, r) for i in cols) + abs(float(r) - target),
                                            abs(float(r) - target), r))

    preferred = mean(runs) if runs else float(median([y for p in pieces for y in p['rows']]))
    plans = [(preferred, indices)]
    # 元セルが2つの高さで配線しているネットを1本の幹にまとめると、その幹が
    # 長く伸びて他ネットの縦枝を塞ぎ短絡になる。既知良品でも11%、短絡で落ちる
    # セルでは28%のネットがこれに該当する。しきい値は設定で下げられる。
    split_gap = float(getattr(grid_policy, 'split_gap_rows', 2) or 2)
    min_cols = int(getattr(grid_policy, 'split_min_columns', 3) or 3)
    if len(pieces) >= min_cols and len(runs) >= 2:
        split = max(range(1, len(runs)), key=lambda i: runs[i][0] - runs[i - 1][0])
        if runs[split][0] - runs[split - 1][0] >= split_gap:
            low, high = mean(runs[:split]), mean(runs[split:])
            # Each trunk spans contiguous columns. Their single shared column
            # joins both trunks without enclosing a loop in crossing ranges.
            options = []
            for bridge in range(1, len(pieces) - 1):
                left, right = indices[:bridge + 1], indices[bridge:]
                for a, b in ((low, high), (high, low)):
                    left_pref = any(extension(i, a) < extension(i, b) for i in left[:-1])
                    right_pref = any(extension(i, b) < extension(i, a) for i in right[1:])
                    if left_pref and right_pref:
                        lo, hi = by_col[bridge]
                        cost = (sum(extension(i, a) for i in left[:-1])
                                + sum(extension(i, b) for i in right[1:])
                                + float(max(hi, a, b) - min(lo, a, b) - (hi - lo)))
                        options.append((cost, bridge, a, b))
            if options:
                _, bridge, a, b = min(options)
                plans = [(a, indices[:bridge + 1]), (b, indices[bridge:])]
    ties = []
    for k, (target, cols) in enumerate(plans):
        candidates = rank(target, cols)
        if grid_policy is not None:
            candidates = grid_policy.allowed_trunk_rows(candidates, target)
            if column_aware:
                candidates = _mid_rows_for_span(
                    candidates, pieces[cols[0]]['x'], pieces[cols[-1]]['x'], pads, geom, floor)
            if not candidates:
                return dict(pieces=pieces, ties=[], error='No native M1 trunk row on the requested routing grid')
        # Start on the common row if possible. The LVS-driven search may
        # need a different row when a foreign terminal blocks the direct line.
        if len(contact_rows) == 1 and contact_rows <= set(candidates):
            direct = next(iter(contact_rows))
            candidates = [direct, *(r for r in candidates if r != direct)]
        ties.append(dict(seg='trunk' if len(plans) == 1 else f'trunk{k}',
                         pieces=cols, y_orig=target, rows=candidates))
    if grid_policy is not None and len(ties) == 2:
        # The second group's bounded rows can exclude all rows compatible
        # with a particular first trunk. Prefer a feasible pair. When the
        # two corridors cannot coexist, use a single trunk for the net.
        first, second = ties
        first['rows'] = [a for a in first['rows'] if any(
            a == b or abs(a - b) >= 2 for b in second['rows'])]
        if not first['rows']:
            rows = grid_policy.allowed_trunk_rows(rank(preferred, indices), preferred)
            if column_aware:
                rows = _mid_rows_for_span(rows, pieces[0]['x'], pieces[-1]['x'], pads, geom, floor)
            ties = [dict(seg='trunk', pieces=indices, y_orig=preferred, rows=rows)]
    return dict(pieces=pieces, ties=ties, error=None)


def tree_segments(pieces, selected):
    """One minimal vertical interval per column and up to two trunk intervals.

    The ordered contiguous groups share only their boundary column. Each
    extreme of an interval is a contact, a bend or a junction. Collinear
    adjacent trunks are merged when both groups choose the same row.
    """
    spans = [list(p['rows']) for p in pieces]
    tracks = defaultdict(list)
    for row, cols in selected:
        for i in cols:
            spans[i].append(row)
        tracks[row].append((pieces[cols[0]]['x'], pieces[cols[-1]]['x']))
    result = []
    for p, rows in zip(pieces, spans):
        x = p['x']
        if min(rows) < max(rows):
            result.append((x, min(rows), x, max(rows)))
    for row, intervals in sorted(tracks.items()):
        merged = []
        for lo, hi in sorted(intervals):
            if merged and lo <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
            else:
                merged.append((lo, hi))
        result.extend((lo, row, hi, row) for lo, hi in merged if lo < hi)
    return result


def validate_tree(segments, anchors):
    """Split at real junctions and contacts, then check reachability, cycles and leaves."""
    anchors = set(anchors)
    if not segments:
        if len(anchors) > 1:
            raise ValueError('multiple contact centers with no M1 connection')
        return
    cuts = [{(x, y), (u, v)} for x, y, u, v in segments]
    horizontal, vertical = [], []
    for i, (x, y, u, v) in enumerate(segments):
        if y == v and x < u:
            horizontal.append(i)
            cuts[i].update((a, b) for a, b in anchors if y == b and x <= a <= u)
        elif x == u and y < v:
            vertical.append(i)
            cuts[i].update((a, b) for a, b in anchors if x == a and y <= b <= v)
        else:
            raise ValueError('invalid M1 centerline')
    for i in horizontal:
        left, row, right, _ = segments[i]
        for j in vertical:
            col, low, _, high = segments[j]
            if left <= col <= right and low <= row <= high:
                cuts[i].add((col, row))
                cuts[j].add((col, row))
    adj = defaultdict(set)
    for points in cuts:
        ordered = sorted(points)
        for a, b in zip(ordered, ordered[1:]):
            adj[a].add(b)
            adj[b].add(a)
    if not anchors <= adj.keys():
        raise ValueError('M1 misses a retained contact center')
    if any(len(neighbors) == 1 and p not in anchors for p, neighbors in adj.items()):
        raise ValueError('M1 leaf has no contact')
    seen = set()
    todo = [next(iter(adj))]
    while todo:
        p = todo.pop()
        if p not in seen:
            seen.add(p)
            todo.extend(adj[p] - seen)
    if len(seen) != len(adj) or sum(map(len, adj.values())) != 2 * (len(adj) - 1):
        raise ValueError('M1 graph is disconnected or contains a cycle')
