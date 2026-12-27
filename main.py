"""Optimal 15-puzzle solver: A* guided by two disjoint pattern databases.

Each test file holds several 4x4 boards back to back (16 integers each,
0 is the blank). For every board we print the minimum number of
single-tile slides needed to reach the solved board, one per line.

Heuristic: the tiles are split into groups of five in two different
ways (two partitions of the 15 tiles). For each group a pattern
database was precomputed offline by 0-1 BFS over the abstract state
(positions of the group's five tiles plus the blank), where sliding a
group tile costs 1 and sliding any other tile costs 0. Summing the
three group values of a partition counts every real move exactly
once, so the sum is an admissible lower bound; we take the maximum
over the two partitions.

The tables store, for each abstract state, (pattern value minus the
group's Manhattan distance) // 2, which is a small non-negative
integer (the difference is always even). Hence for a board

    h = manhattan_total + 2 * max(residual_sum_partition_a,
                                   residual_sum_partition_b)

Table entries are indexed by the lexicographic rank of the six
distinct cells (five tile positions, then the blank). tables.txt
holds the six tables, lzma-compressed and base64-encoded, one per
line, in the group order below.

A* expands boards in order of g + h (ties broken towards larger g),
which proves each printed number optimal: the goal board is only
accepted when it is popped with the smallest f in the frontier.
"""

import base64
import heapq
import lzma
import os
import sys

PARTITIONS = [
    [(1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)],
    [(1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)],
]

NEIGH = []
for _i in range(16):
    _r, _c = divmod(_i, 4)
    _ns = []
    if _r > 0:
        _ns.append(_i - 4)
    if _r < 3:
        _ns.append(_i + 4)
    if _c > 0:
        _ns.append(_i - 1)
    if _c < 3:
        _ns.append(_i + 1)
    NEIGH.append(tuple(_ns))

MD = [tuple(abs(p // 4 - (t - 1) // 4) + abs(p % 4 - (t - 1) % 4)
            for p in range(16)) for t in range(16)]
SH = [4 * i for i in range(16)]
MDDELTA = [0] * 4096
for _t in range(16):
    for _a in range(16):
        for _b in range(16):
            MDDELTA[_t * 256 + _a * 16 + _b] = MD[_t][_a] - MD[_t][_b]
GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))


def load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables.txt")
    with open(path, "rb") as fh:
        lines = fh.read().split()
    tables = [lzma.decompress(base64.b64decode(line)) for line in lines]
    # INFO1[tile] / INFO2[tile]: (table, group index, shifts of the
    # group's five tiles inside the packed position integer)
    infos = []
    for pi, groups in enumerate(PARTITIONS):
        info = [None] * 16
        for gi, group in enumerate(groups):
            for t in group:
                info[t] = (tables[pi * 3 + gi], gi) + tuple(4 * x for x in group)
        infos.append(info)
    return tables, infos[0], infos[1]


TABLES, INFO1, INFO2 = load_tables()


def residual(tab, pos_int, s0, s1, s2, s3, s4, blank):
    p0 = (pos_int >> s0) & 15
    p1 = (pos_int >> s1) & 15
    p2 = (pos_int >> s2) & 15
    p3 = (pos_int >> s3) & 15
    p4 = (pos_int >> s4) & 15
    c1 = p1 - (p0 < p1)
    c2 = p2 - (p0 < p2) - (p1 < p2)
    c3 = p3 - (p0 < p3) - (p1 < p3) - (p2 < p3)
    c4 = p4 - (p0 < p4) - (p1 < p4) - (p2 < p4) - (p3 < p4)
    c5 = blank - (p0 < blank) - (p1 < blank) - (p2 < blank) - (p3 < blank) - (p4 < blank)
    return tab[p0 * 360360 + c1 * 24024 + c2 * 1716 + c3 * 132 + c4 * 11 + c5]


def solve(board_list):
    # Pack the board and the tile positions into 64-bit integers,
    # one nibble per cell / per tile.
    board = 0
    pos_int = 0
    blank = 0
    md = 0
    for i, t in enumerate(board_list):
        board |= t << (4 * i)
        pos_int |= i << (4 * t)
        if t == 0:
            blank = i
        else:
            md += MD[t][i]
    vals = 0
    sums = []
    for pi, groups in enumerate(PARTITIONS):
        s = 0
        for gi, group in enumerate(groups):
            v = residual(TABLES[pi * 3 + gi], pos_int,
                         4 * group[0], 4 * group[1], 4 * group[2],
                         4 * group[3], 4 * group[4], blank)
            vals |= v << (3 * (pi * 3 + gi))
            s += v
        sums.append(s)
    h = md + 2 * max(sums)
    vals |= md << 18
    # Heap entries: (f, -g, packed state). The packed state holds the
    # board, blank cell, packed positions and the six residual values
    # plus the Manhattan total.
    heap = [(h, 0, board | (blank << 64) | (pos_int << 68) | (vals << 132))]
    best = {board: 0}
    heappop = heapq.heappop
    heappush = heapq.heappush
    while heap:
        f, negg, packed = heappop(heap)
        g = -negg
        board = packed & ((1 << 64) - 1)
        if best.get(board, 99) < g:
            continue
        if board == GOAL:
            return g
        blank = (packed >> 64) & 15
        pos_int = (packed >> 68) & ((1 << 64) - 1)
        vals = packed >> 132
        md = vals >> 18
        v0 = vals & 7
        v1 = (vals >> 3) & 7
        v2 = (vals >> 6) & 7
        v3 = (vals >> 9) & 7
        v4 = (vals >> 12) & 7
        v5 = (vals >> 15) & 7
        sum_a = v0 + v1 + v2
        sum_b = v3 + v4 + v5
        ng = g + 1
        sh_blank = SH[blank]
        for nb in NEIGH[blank]:
            sh_nb = SH[nb]
            t = (board >> sh_nb) & 15
            child = board ^ (t << sh_blank) ^ (t << sh_nb)
            if best.get(child, 99) <= ng:
                continue
            d = blank ^ nb
            cpos = pos_int ^ (d << SH[t]) ^ d
            tab, gi, s0, s1, s2, s3, s4 = INFO1[t]
            p0 = (cpos >> s0) & 15
            p1 = (cpos >> s1) & 15
            p2 = (cpos >> s2) & 15
            p3 = (cpos >> s3) & 15
            p4 = (cpos >> s4) & 15
            c1 = p1 - (p0 < p1)
            c2 = p2 - (p0 < p2) - (p1 < p2)
            c3 = p3 - (p0 < p3) - (p1 < p3) - (p2 < p3)
            c4 = p4 - (p0 < p4) - (p1 < p4) - (p2 < p4) - (p3 < p4)
            nva = tab[p0 * 360360 + c1 * 24024 + c2 * 1716 + c3 * 132 + c4 * 11
                      + nb - (p0 < nb) - (p1 < nb) - (p2 < nb) - (p3 < nb) - (p4 < nb)]
            tab, gj, s0, s1, s2, s3, s4 = INFO2[t]
            p0 = (cpos >> s0) & 15
            p1 = (cpos >> s1) & 15
            p2 = (cpos >> s2) & 15
            p3 = (cpos >> s3) & 15
            p4 = (cpos >> s4) & 15
            c1 = p1 - (p0 < p1)
            c2 = p2 - (p0 < p2) - (p1 < p2)
            c3 = p3 - (p0 < p3) - (p1 < p3) - (p2 < p3)
            c4 = p4 - (p0 < p4) - (p1 < p4) - (p2 < p4) - (p3 < p4)
            nvb = tab[p0 * 360360 + c1 * 24024 + c2 * 1716 + c3 * 132 + c4 * 11
                      + nb - (p0 < nb) - (p1 < nb) - (p2 < nb) - (p3 < nb) - (p4 < nb)]
            sa = sum_a - (v0 if gi == 0 else v1 if gi == 1 else v2) + nva
            sb = sum_b - (v3 if gj == 0 else v4 if gj == 1 else v5) + nvb
            cmd = md + MDDELTA[t * 256 + blank * 16 + nb]
            h = cmd + 2 * (sa if sa > sb else sb)
            cvals = (vals & ~(7 << (3 * gi)) & ~(7 << (3 * (3 + gj)))
                     & ((1 << 18) - 1)) | (nva << (3 * gi)) | (nvb << (3 * (3 + gj))) | (cmd << 18)
            best[child] = ng
            heappush(heap, (ng + h, -ng,
                            child | (nb << 64) | (cpos << 68) | (cvals << 132)))
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    answers = []
    for i in range(0, len(nums) - 15, 16):
        answers.append(str(solve(nums[i:i + 16])))
    text = "\n".join(answers)
    if text:
        text += "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
