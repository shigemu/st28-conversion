"""全ネットの水平幹の行を *同時に* 決める。

従来は trunk_plan がネット単位で行を順位付けし、衝突は実展開後の検査で
初めて判明し、外側の探索が tie_rank をずらして再試行していた。候補空間は
おおよそ (行数)^(ネット数) で、32回の試行では届かない。

ここでは

  変数   : 各ネットの各幹に与える行
  制約   : 別ネットの M1 同士が floor nm 未満に近づかない
           同一ネットの2本の幹は 2 行以上離す(既存仕様)
  目的   : 元レイアウトの高さからのずれの合計(小さいほど忠実)

を分枕限定で解き、良い順に複数の解を返す。返り値は既存の tie_rank と
同じ形((識別子, seg) -> 候補順位)なので、下流は変更せずに使える。

間隔判定は row_geometry の実測モデルによる予測である。採否は従来どおり
実展開と m1_spacing / layout_lvs が決める。ここで解が見つかっても合格が
保証されるわけではなく、逆に「解なし」は floor を下げて再探索できる。
"""
from fractions import Fraction as F

from row_geometry import DRC_NM, FLOOR_NM, Geometry, gap
from trunk_tree import tree_segments


def _f(v):
    return F(str(v))


class NetProblem:
    """1ネット分の行割り当て問題。

    key    : tie_rank のキーに使う識別子
    pieces : trunk_plan が返した pieces
    ties   : trunk_plan が返した ties (各 dict に seg / pieces / rows / y_orig)
    pads   : このネットの接点 M1 パッド矩形。行選択に依存しない固定形状
    net    : 同一ネット同士を衝突に数えないための名前
    """

    __slots__ = ('key', 'pieces', 'ties', 'pads', 'net')

    def __init__(self, key, pieces, ties, pads=(), net=None):
        self.key = key
        self.pieces = pieces
        self.ties = list(ties)
        self.pads = list(pads)
        self.net = net


class OffsetProblem:
    """ゲート接点のオフセット(L / 中央 / R)を行割り当てと同時に決める変数。

    ゲート接点は列も行も動かない。マクロが変わると M1 パッドが 18 nm ずつ
    横にずれるだけなので、幹の計画とは独立に扱える。先にオフセットを決めて
    から行を決めると、接点は離れたのに配線同士が近づく（ww が小さくなる）
    ことが起きるため、同じ問題として解く。

    options : [(ラベル, [矩形...], コスト)] ラベルは 'left'/'center'/'right'
    """

    __slots__ = ('key', 'net', 'options', 'wired')

    def __init__(self, key, net, options, wired=True):
        self.key = key
        self.net = net
        self.wired = bool(wired)
        self.options = [(label, list(rects), float(cost)) for label, rects, cost in options]


def _net_rects(problem, rows, geom):
    """選んだ行の組に対するこのネットの M1 矩形すべて。

    (is_lone_pad, rect) で返す。m1_spacing は接点同士を測らないが、
    expanded_m1_entities は「配線につながった接点」を配線の一部として
    まとめるので、配線を持つネットの接点は配線として扱う。孤立した
    接点(配線を持たないネット)だけが本当の「接点」である。
    """
    selected = [(r, t['pieces']) for r, t in zip(rows, problem.ties)]
    wired = bool(problem.ties)
    rects = [(not wired, r) for r in problem.pads]
    for seg in tree_segments(problem.pieces, selected):
        rects.append((False, geom.segment(seg)))
    return rects


def _self_ok(rows):
    """同一ネットの2本の幹は同じ行か 2 行以上離す(既存 column_place と同じ)。"""
    for i, a in enumerate(rows):
        for b in rows[i + 1:]:
            if a != b and abs(a - b) < 2:
                return False
    return True


def _clash(rects_a, rects_b, floor):
    """別ネット間の衝突。孤立した接点同士だけ見ない。

    m1_spacing.measure は `kind == 'contact'` の対を飛ばすので、配線を
    持たないネットの接点同士は規則の対象外。それ以外（配線と配線、
    配線と接点、配線につながった接点同士）はすべて測られる。
    """
    for lone_a, a in rects_a:
        for lone_b, b in rects_b:
            if lone_a and lone_b:
                continue
            if gap(a, b) < floor:
                return True
    return False


def _cost(problem, rows, native, extra_penalty):
    total = 0.0
    for r, t in zip(rows, problem.ties):
        total += abs(float(r) - float(t.get('y_orig', r)))
        if native and _f(r) not in native:
            total += extra_penalty
    return total


def assign_rows(problems, geom=None, *, floor=DRC_NM, native_rows=None,
                extra_penalty=0.25, limit=4, max_nodes=200000, max_options=64):
    """良い順に最大 limit 個の割り当てを返す。

    返り値 : [ (cost, {(key, seg): rank}, {gate_id: ラベル}) , ... ]  cost 昇順
             解が無ければ空リスト。max_nodes を超えたら見つかった分だけ返す。
    """
    geom = geom or Geometry()
    native = {_f(r) for r in native_rows} if native_rows else None

    # 各ネットの候補(行の組)を、コストの小さい順に展開しておく
    table = []
    for p in problems:
        if isinstance(p, OffsetProblem):
            lone = not p.wired
            opts = sorted(((label, [(lone, r) for r in rects], c)
                           for label, rects, c in p.options), key=lambda o: o[2])
            if not opts:
                return []
            table.append((p, opts))
            continue
        if not p.ties:
            table.append((p, [((), _net_rects(p, [], geom), 0.0)]))
            continue
        combos = [[]]
        for t in p.ties:
            combos = [c + [_f(r)] for c in combos for r in t['rows']]
        # 先にコストで並べて打ち切り、残ったものだけ矩形を起こす
        ranked = sorted(((tuple(c), _cost(p, c, native, extra_penalty))
                         for c in combos if _self_ok(c)), key=lambda o: o[1])
        if not ranked:
            return []
        options = [(rows, _net_rects(p, list(rows), geom), c)
                   for rows, c in ranked[:max_options]]
        table.append((p, options))

    # 制約の厳しいネット(候補が少ない / 形が大きい)を先に決める
    order = sorted(range(len(table)), key=lambda i: (len(table[i][1]), -len(table[i][1][0][1])))

    found = []
    nodes = [0]
    cutoff = [float('inf')]        # limit 個そろった後の打ち切り線

    def rec(depth, chosen, cost):
        if nodes[0] >= max_nodes:
            return
        nodes[0] += 1
        if cost > cutoff[0]:
            return
        if depth == len(order):
            found.append((cost, [(i, rows) for i, rows, _, _ in chosen]))
            found.sort(key=lambda fc: fc[0])
            del found[limit:]
            if len(found) >= limit:
                cutoff[0] = found[-1][0]
            return
        i = order[depth]
        p, options = table[i]
        for rows, rects, c in options:
            if cost + c > cutoff[0]:
                break                      # options はコスト昇順なので以降も超える
            # 同一ネット同士は衝突に数えない（接続すべき相手なので）
            if any(_clash(rects, prev, floor)
                   for _, _, prev, prev_net in chosen
                   if prev_net is None or p.net is None or prev_net != p.net):
                continue
            chosen.append((i, rows, rects, p.net))
            rec(depth + 1, chosen, cost + c)
            chosen.pop()

    rec(0, [], 0.0)

    out = []
    for cost, picks in found:
        ranks, offsets = {}, {}
        for i, rows in picks:
            p = table[i][0]
            if isinstance(p, OffsetProblem):
                offsets[p.key] = rows          # ラベル('left'/'center'/'right')
                continue
            for r, t in zip(rows, p.ties):
                ranks[(p.key, t['seg'])] = t['rows'].index(r)
        out.append((cost, ranks, offsets))
    return out


def diagnose(problems, geom=None, *, floor=DRC_NM):
    """解が無いときに、どのネット対が両立しないかを返す。

    ある2ネットが「どの行の組でも衝突する」なら、行の選び方では直らない。
    その原因は主に、幹が1本の連続区間であること。接点が列 0 と 9 にあれば
    幹は 0..9 を占めるので、間の列を別ネットの縦枝が通れない。次の一手は
    幹の分割(1ネットに3本以上の幹を許す)になる。

    返り値 : dict(pairs=[(key_a, key_b, 両立する組の数, 総数)],
                  hard=[(key_a, key_b)],      # 0 組 = 行では直らない
                  spans={key: (左列, 右列)})
    """
    geom = geom or Geometry()
    prepared = []
    for p in problems:
        if isinstance(p, OffsetProblem):
            lone = not p.wired
            prepared.append((p, [[(lone, r) for r in rects] for _, rects, _ in p.options],
                             ('-', '-')))
            continue
        combos = [[]]
        for t in p.ties:
            combos = [c + [_f(r)] for c in combos for r in t['rows']]
        combos = [c for c in combos if _self_ok(c)] or [[]]
        xs = [pc['x'] for pc in p.pieces] or [0]
        prepared.append((p, [(_net_rects(p, c, geom)) for c in combos],
                         (min(xs), max(xs))))
    pairs, hard = [], []
    for i in range(len(prepared)):
        for j in range(i + 1, len(prepared)):
            (pa, ra, _), (pb, rb, _) = prepared[i], prepared[j]
            if pa.net is not None and pa.net == pb.net:
                continue
            ok = sum(1 for x in ra for y in rb if not _clash(x, y, floor))
            pairs.append((pa.key, pb.key, ok, len(ra) * len(rb)))
            if ok == 0:
                hard.append((pa.key, pb.key))
    return dict(pairs=pairs, hard=hard,
                spans={p.key: (str(s[0]), str(s[1])) for p, _, s in prepared})


def relax_sequence(floor=DRC_NM):
    """floor を段階的に下げる順序。45 で解けなければ 31 -> 15 を試す。

    FLOOR_NM(15 nm)より下は返さない。PARDS の参考レイアウト自身の最悪値が
    15 nm なので、そこが動かせない下限である。
    """
    floor = float(floor)
    out = [floor]
    for s in (31.0, FLOOR_NM):
        if s < out[-1]:
            out.append(s)
    return out
