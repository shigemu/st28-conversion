"""Routing grid and centerline separation, expressed in symbolic PARDS units."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import sqrt


FORBIDDEN_HORIZONTAL_ROWS = frozenset((Fraction(4), Fraction(5)))

# 行 4 / 5 を「全面禁止」から「ゲート接点がある列だけ禁止」に切り替える
# 実行時スイッチ。既定は従来どおり全面禁止で、conversion.yaml の
# routing.column_aware_mid_rows: true で generate_cell が開ける。
_MID_ROW_POLICY = dict(column_aware=False, floor_nm=None)


def set_mid_row_policy(column_aware=False, floor_nm=None):
    """行 4 / 5 の扱いを設定する。1回の変換の最初に呼ぶ。"""
    _MID_ROW_POLICY['column_aware'] = bool(column_aware)
    _MID_ROW_POLICY['floor_nm'] = floor_nm


def mid_row_policy():
    return dict(_MID_ROW_POLICY)


def _fraction(number):
    return Fraction(str(number))


def _gate_pad_clash(obj, objects, floor_nm):
    """この水平 M1 が、別ネットのゲート接点パッドに floor 未満で近づくか。

    行 4 / 5 が塞がれる理由はゲート接点(Y=4.5)の M1 パッドであり、
    パッドが無い列では塞がる理由がない。実測形状で距離を測る。
    """
    from row_geometry import DRC_NM, Geometry, gap

    geom = Geometry()
    floor = DRC_NM if floor_nm is None else float(floor_nm)
    x1, y1, x2, y2 = map(_fraction, obj['coordinates'])
    wire = geom.h_wire(min(x1, x2), max(x1, x2), y1)
    for other in objects:
        if other.get('role') != 'gate_contact':
            continue
        if other.get('net') is not None and other.get('net') == obj.get('net'):
            continue
        col, row = (_fraction(v) for v in other['coordinates'][:2])
        pad = geom.pad(other.get('symbol') or 'PLCONTV', col, row)
        if pad is not None and gap(wire, pad) < floor:
            return True
    return False


def forbidden_horizontal_m1(objects):
    """Identify horizontal signal M1 on the reserved Y rows, in symbolic units.

    Column-aware mode keeps a run on row 4 or 5 when no foreign gate pad is
    close enough to short it; the blanket ban is the default.
    """
    column_aware = _MID_ROW_POLICY['column_aware']
    floor_nm = _MID_ROW_POLICY['floor_nm']
    wrong_rows = []
    for obj in objects:
        if obj['role'] != 'signal_wire' or obj['symbol'] != 'M1':
            continue
        x1, y1, x2, y2 = map(_fraction, obj['coordinates'])
        if x1 == x2 or y1 != y2 or y1 not in FORBIDDEN_HORIZONTAL_ROWS:
            continue
        if column_aware and not _gate_pad_clash(obj, objects, floor_nm):
            continue
        wrong_rows.append(obj['id'])
    return wrong_rows


@dataclass(frozen=True)
class GridPolicy:
    dx: Fraction
    dy: Fraction
    min_gap: Fraction
    max_shift: Fraction
    record_violations: bool
    extra_rows: tuple = ()
    column_aware_mid_rows: bool = False
    split_gap_rows: Fraction = Fraction(2)
    split_min_columns: int = 3

    @classmethod
    def from_rules(cls, rules):
        config = rules.get('conversion_config')
        if config is None:
            return None
        grid, routing = config['grid'], config['routing']
        x, y = _fraction(grid['gx_step']), _fraction(grid['gy_step'])
        mode = grid['mode']
        if x <= 0 or y <= 0 or mode not in ('pitch', 'divisions'):
            raise ValueError('invalid routing grid mode or pitch')
        if mode == 'divisions':
            if x.denominator != 1 or y.denominator != 1:
                raise ValueError('grid divisions must be positive integers')
            x, y = 1 / x, 1 / y
        # max_shift_grid: null で窓を撤廃する。元 SKY130 の y は別ピッチの
        # 座標なので、初期解のヒントには使えても探索範囲の上限にはできない。
        shift = routing.get('max_shift_grid')
        extra = tuple(_fraction(r) for r in (routing.get('extra_trunk_rows') or ()))
        return cls(x, y, _fraction(routing['min_wire_gap_grid']),
                   None if shift is None else _fraction(shift), routing['record_violations'],
                   extra, bool(routing.get('column_aware_mid_rows', False)),
                   _fraction(routing.get('trunk_split_gap_rows', 2)),
                   int(routing.get('trunk_split_min_columns', 3)))

    def allowed_trunk_rows(self, native_rows, target):
        """Intersect the YAML lattice with native tracks, then bound displacement.

        A free trunk originates on the legal row nearest the source height;
        either tied nearest row is a valid origin. Fixed contact Ys are never
        rounded to this routing lattice.
        """
        banned = frozenset() if self.column_aware_mid_rows else FORBIDDEN_HORIZONTAL_ROWS
        rows = [r for r in native_rows
                if _fraction(r) not in banned and _fraction(r) % self.dy == 0]
        if not rows:
            return []
        if self.max_shift is None:
            return rows
        target = _fraction(target)
        distances = {r: abs(_fraction(r) - target) for r in rows}
        nearest_distance = min(distances.values())
        nearest = [r for r in rows if distances[r] == nearest_distance]
        limit = self.max_shift * self.dy
        return [r for r in rows if any(abs(_fraction(r) - origin) <= limit for origin in nearest)]

    def gap_report(self, objects):
        """Measure Euclidean separation of unlike signal M1 centerlines.

        The x and y axes are scaled by the configured routing grid steps.
        Native contact enclosures and generated rails are checked separately
        on the actual expanded metal with the mask-rule value in nm.
        """
        lines = []
        for obj in objects:
            if obj['role'] != 'signal_wire' or obj['symbol'] != 'M1':
                continue
            x, y, u, v = map(_fraction, obj['coordinates'])
            if x != u and y != v:
                raise ValueError('expected a rectilinear M1 signal wire')
            box = min(x,u), min(y,v), max(x,u), max(y,v)
            lines.append((obj, box))
        best = None
        below, count, affected = [], 0, set()
        for (left, a), (right, b) in combinations(lines, 2):
            if left['net'] == right['net']:
                continue
            dx = max(0, a[0]-b[2], b[0]-a[2]) / self.dx
            dy = max(0, a[1]-b[3], b[1]-a[3]) / self.dy
            gap2 = dx*dx + dy*dy
            if best is None or gap2 < best:
                best = gap2
            if gap2 >= self.min_gap*self.min_gap:
                continue
            count += 1
            affected.update((left['net'], right['net']))
            if self.record_violations:
                below.append(dict(first=left['id'], second=right['id'],
                                  first_net=left['net'], second_net=right['net'],
                                  first_line=list(map(str, left['coordinates'])),
                                  second_line=list(map(str, right['coordinates'])),
                                  distance_grid=sqrt(gap2)))
        report = dict(minimum_required_grid=float(self.min_gap),
                      min_wire_gap_grid=None if best is None else sqrt(best),
                      grid_spacing_violations=count,
                      gx_step_symbolic=str(self.dx), gy_step_symbolic=str(self.dy))
        if self.record_violations:
            report['violations'] = below
        return report, affected
