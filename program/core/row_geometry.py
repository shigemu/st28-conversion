"""ST28 PARDS の記号座標 -> 実マスク nm の幾何モデル。

403セルの実展開から回帰した定数で、各記号種の形状は偏差 0.6 nm 以内で
再現する。PARDS を起動せずに別ネット間隔を判定できるため、行割り当ての
探索中に「展開しないと分からない」を取り除くために使う。

このモジュールは判定の *最終権限ではない*。採否は従来どおり実展開と
m1_spacing / layout_lvs が決める。ここでの判定は探索を導くためのもので、
誤差があれば効率が落ちるだけで、合格基準は緩まない。

座標系
  x_nm = X_PITCH * col  (+ セルごとの定数。間隔計算では打ち消えるので 0)
  y_nm = Y_PITCH * row

水平 M1 (行 r)   : y = 100r - 59 .. 100r - 9      (幅 50 nm = Metal1Width)
垂直 M1 (列 c)   : x = 136c - 25 .. 136c + 25     (幅 50 nm = Metal1Width)
接点の M1 パッド : cut を x +-5 / y +-21 だけ太らせた矩形 (ゲート接点なら幅 82 nm)

配線の幅に 82 nm (cut 40 + 囲み 21x2) を使っていたのは誤りで、それは
接点パッドの寸法である。既知良品909レイアウトとの照合で、配線間隔を
常に 19 nm 厳しく見積もっていたことが分かり 50 nm に直した。
"""
from fractions import Fraction as F

X_PITCH_NM = 100           # 記号1列あたりの nm は呼び出し側から渡す(既定は下の DEFAULT)
DEFAULT_X_PITCH_NM = 136
Y_PITCH_NM = 100

H_M1_LO, H_M1_HI = -59, -9          # 水平 M1 の y オフセット（幅 50 nm = Metal1Width）
V_M1_LO, V_M1_HI = -25, 25          # 垂直 M1 の x オフセット（幅 50 nm = Metal1Width）
# 端の伸ばしは 0。既知良品166件への当てはめで、端を伸ばさないのが最良だった
# （±41 nm は接点パッドの半幅を端に流用した誤りで、常に 19 nm 厳しすぎた）。
END_X, END_Y = 0, 0

PAD_ENC_X, PAD_ENC_Y = 5, 21        # cut -> M1 パッドの囲み

# 記号ごとの cut 矩形 (x1, y1, x2, y2) をシンボル中心からのオフセットで
CUT_RECTS = {
    'PDCONTH': (-20, -39, 20, 1),
    'PDCONTV': (-20, -39, 20, 1),
    'NDCONTH': (-20, -1, 20, 39),
    'NDCONTV': (-20, -1, 20, 39),
    'PLCONTV': (-25, -70, 15, -30),
    'OFFSETL': (-43, -70, -3, -30),
    'OFFSETR': (-7, -70, 33, -30),
}

# 複合シンボル名の読み替え。PLCONTV_OFFSETL/R は左右にずらしたゲート接点で、
# 実測した OFFSETL / OFFSETR の cut がそれに当たる。
CUT_ALIASES = {
    'PLCONTV_OFFSETL': 'OFFSETL',
    'PLCONTV_OFFSETR': 'OFFSETR',
    'PLCONT': 'PLCONTV',
    'PLCONTH': 'PLCONTV',
}

# 未知のシンボルを「障害物なし」として扱うと短絡を見落とすので、
# 既知の cut をすべて含む保守的な矩形を当てる。
UNKNOWN_CUT = (min(r[0] for r in CUT_RECTS.values()), min(r[1] for r in CUT_RECTS.values()),
               max(r[2] for r in CUT_RECTS.values()), max(r[3] for r in CUT_RECTS.values()))

CUT_PITCH_NM = 118          # 78 nm 規則 + cut 高さ 40 nm
FLOOR_NM = 15               # PARDS 参考レイアウト自身の最悪値。これは絶対に守る
DRC_NM = 45                 # 学習データ採用の既定下限


def _f(v):
    return F(str(v))


class Geometry:
    """記号座標を nm 矩形に写す。ypos は行 -> nm の校正表(任意)。

    校正表を渡すと N 側の拡散クランプ(mos_rows.N=2 により 2.5/3 行が
    2 行に落ちる)まで含めて正確になる。渡さなければ等間隔近似を使う。
    """

    def __init__(self, x_pitch=DEFAULT_X_PITCH_NM, y_pitch=Y_PITCH_NM, ypos=None):
        self.x_pitch = int(x_pitch)
        self.y_pitch = int(y_pitch)
        self.ypos = {_f(k): float(v) for k, v in (ypos or {}).items()}

    def x(self, col):
        return float(_f(col)) * self.x_pitch

    def y(self, row):
        r = _f(row)
        if r in self.ypos:
            return self.ypos[r]
        return float(r) * self.y_pitch

    def h_wire(self, x1, x2, row):
        """水平 M1 の矩形。x1 <= x2。"""
        a, b = sorted((self.x(x1), self.x(x2)))
        y = self.y(row)
        return (a - END_X, y + H_M1_LO, b + END_X, y + H_M1_HI)

    def v_wire(self, col, y1, y2):
        """垂直 M1 の矩形。y1 <= y2。"""
        a, b = sorted((self.y(y1), self.y(y2)))
        x = self.x(col)
        return (x + V_M1_LO, a - END_Y, x + V_M1_HI, b + END_Y)

    def segment(self, seg):
        """tree_segments の (x1, y1, x2, y2) を矩形にする。"""
        x1, y1, x2, y2 = (_f(v) for v in seg)
        if y1 == y2:
            return self.h_wire(x1, x2, y1)
        if x1 == x2:
            return self.v_wire(x1, y1, y2)
        raise ValueError('segment is not rectilinear: %r' % (seg,))

    def cut(self, symbol, col, row):
        """記号の cut 矩形。symbol が None のときだけ None を返す。

        未知の名前は保守的な矩形に落とす。知らない接点を無視すると短絡を
        見落とすため、取りこぼしよりも過剰に見積もる側に倒す。
        """
        if symbol is None:
            return None
        name = CUT_ALIASES.get(symbol, symbol)
        r = CUT_RECTS.get(name)
        if r is None:
            r = CUT_RECTS.get(name.split('_', 1)[0], UNKNOWN_CUT)
        x, y = self.x(col), self.y(row)
        return (x + r[0], y + r[1], x + r[2], y + r[3])

    def pad(self, symbol, col, row):
        """接点の M1 パッド。cut を囲み分だけ太らせる。"""
        c = self.cut(symbol, col, row)
        if c is None:
            return None
        return (c[0] - PAD_ENC_X, c[1] - PAD_ENC_Y, c[2] + PAD_ENC_X, c[3] + PAD_ENC_Y)


def gap(a, b):
    """2矩形の最短距離。重なりは負。"""
    dx = max(b[0] - a[2], a[0] - b[2], 0.0)
    dy = max(b[1] - a[3], a[1] - b[3], 0.0)
    if dx == 0.0 and dy == 0.0:
        return -min(min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1]))
    if dx == 0.0:
        return dy
    if dy == 0.0:
        return dx
    return (dx * dx + dy * dy) ** 0.5


def min_gap(rects_a, rects_b):
    best = None
    for a in rects_a:
        for b in rects_b:
            g = gap(a, b)
            if best is None or g < best:
                best = g
                if best < 0:
                    return best
    return best


def center_distance(a, b):
    ax, ay = (a[0] + a[2]) / 2.0, (a[1] + a[3]) / 2.0
    bx, by = (b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0
    return ((ax - bx) ** 2 + (ay - by) ** 2) ** 0.5


def usable_horizontal_rows(geom, rows, gate_row=F(9, 2), floor=DRC_NM):
    """ゲート接点を持つ列で floor 以上を確保できる行だけを返す。

    PLCONTV のパッドと水平 M1 の y 間隔で判定する。x 方向は同じ列を
    想定しているので最悪条件になる。
    """
    pad = geom.pad('PLCONTV', 0, gate_row)
    out = []
    for r in rows:
        w = geom.h_wire(0, 0, r)
        if gap(w, pad) >= floor:
            out.append(_f(r))
    return out
