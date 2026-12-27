"""Exact solver for the 4x4 sliding 15-puzzle.

Method: A* search (bucket priority queue ordered by f = g + h, then by
smaller h) guided by the maximum of four additive disjoint pattern
database (PDB) readings.

Each reading partitions the 15 tiles into three disjoint groups of five.
For a group, the shipped table gives, for every placement of its five
tiles, the minimum number of moves of those tiles needed to bring them
home in the abstract puzzle where the other tiles are ignored and the
blank may start anywhere (the value is stored as the excess over the
group's Manhattan distance).  A real solution moves exactly one tile
per move, and that move is charged to the single group containing the
tile, so the sum of the three group values never exceeds the true
number of moves: the bound is admissible.  For the first partition a
second shipped bitset adds a correction of 2 when the blank lies in a
component of the free cells from which the abstract distance is larger
than its minimum over blank positions (capped at 2, so still a lower
bound).  The four readings are two partitions, each also read on the
transposed board (transposition fixes the blank's goal cell, so the
transposed board has the same optimum and its bound is admissible for
the original).  The maximum of admissible bounds is admissible.

A* therefore proves optimality: it returns the goal only when the goal
is removed from the frontier with the smallest f, and every other
frontier node has f at least as large, so no shorter solution exists.
Nodes reached again with fewer moves are reopened (the bound is not
assumed consistent).

Tables are precomputed offline and shipped in table.txt as base64 text:
an LZMA stream holding five 1 MiB excess tables (two groups of the
first partition share a table by mirror symmetry) followed by a zlib
stream holding two correction bitsets.  They are unpacked once per run.

Input/output: reads the sole file in /input and writes /output/<id>.out
with the same <id>, one answer per board, boards back to back with no
count.  Optional argv[1]/argv[2] override the input/output paths for
local testing; the grader runs with no arguments.
"""

import binascii
import lzma
import os
import sys
import zlib

# --- board geometry -------------------------------------------------------
NEIGH = []
for _c in range(16):
    _r, _col = _c // 4, _c % 4
    _ns = []
    if _r > 0:
        _ns.append(_c - 4)
    if _r < 3:
        _ns.append(_c + 4)
    if _col > 0:
        _ns.append(_c - 1)
    if _col < 3:
        _ns.append(_c + 1)
    NEIGH.append(tuple(_ns))
NEIGH = tuple(NEIGH)
# NEIGH_EXCL[blank][prev + 1]: neighbours of blank except prev, so the
# search never slides a tile straight back where it came from.
NEIGH_EXCL = tuple(
    tuple(tuple(q for q in NEIGH[blank] if q != prev)
          for prev in range(-1, 16))
    for blank in range(16))

GOAL = sum((i + 1) << (4 * i) for i in range(15))
IDENT = list(range(16))
MIRROR = [(c // 4) * 4 + (3 - c % 4) for c in range(16)]   # left-right flip
TRANSP = [(c % 4) * 4 + c // 4 for c in range(16)]          # transpose cell
TMAP = [0] * 16                                             # transposed tile
for _t in range(1, 16):
    TMAP[_t] = ((_t - 1) % 4) * 4 + (_t - 1) // 4 + 1


def _manh(tile, cell):
    g = tile - 1
    return abs(g // 4 - cell // 4) + abs(g % 4 - cell % 4)


# --- partitions -----------------------------------------------------------
# Each group: (tiles in code order, excess-table index, position
# transform applied before indexing, correction-bitset index or -1).
# Partition 1 groups 0 and 1 are mirror images and share table 0 and
# correction bitset 0; group 1 lists its tiles in mirror order and its
# positions are mirrored before indexing.
CLUSTERS = [
    ([1, 2, 5, 6, 9], 0, IDENT, 0),
    ([4, 3, 8, 7, 12], 0, MIRROR, 0),
    ([10, 11, 13, 14, 15], 1, IDENT, 1),
]
FRAME = [
    ([1, 2, 3, 4, 8], 2, IDENT, -1),
    ([12, 15, 14, 13, 9], 3, IDENT, -1),
    ([5, 6, 7, 10, 11], 4, IDENT, -1),
]
READINGS = [(False, CLUSTERS), (True, CLUSTERS),
            (False, FRAME), (True, FRAME)]


def _load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'table.txt')
    with open(path, 'rb') as fh:
        payload = binascii.a2b_base64(fh.read())
    n = int.from_bytes(payload[:3], 'big')
    excess = lzma.decompress(payload[3:3 + n])
    corr = zlib.decompress(payload[3 + n:])
    tables = [excess[i * 1048576:(i + 1) * 1048576] for i in range(5)]
    bitsets = [corr[i * 2097152:(i + 1) * 2097152] for i in range(2)]
    return tables, bitsets


TABLES, CORR = _load_tables()

# --- precomputed move tables ----------------------------------------------
# MOVE[tile*256 + blank*16 + q] = (codepack deltas for the four
# readings, Manhattan delta, correction blank nibbles for readings 1-2)
# where q is the cell the tile slides from and blank is where it lands.
# A codepack holds the three group codes of a reading, 20 bits each
# (five 4-bit tile positions); a move changes exactly one group code.
# INFO[tile] holds the table objects and shifts used to update the
# stored per-group values (packed 5 bits each into one integer).
_deltas = [[0] * (16 * 256) for _ in range(4)]
_corrblank = [[0] * (16 * 256) for _ in range(2)]
_info = [None] * 16
for _ri, (_trans, _groups) in enumerate(READINGS):
    _where = {}
    for _gi, (_tiles, _tab, _tr, _corr) in enumerate(_groups):
        for _si, _t in enumerate(_tiles):
            _where[_t] = (_gi, _si, _tab, _tr, _corr)
    for _t in range(1, 16):
        _et = TMAP[_t] if _trans else _t
        _gi, _si, _tab, _tr, _corr = _where[_et]
        if _info[_t] is None:
            _info[_t] = []
        _info[_t].append(TABLES[_tab])
        _info[_t].append(20 * _gi)
        _info[_t].append(5 * (3 * _ri + _gi))
        if _ri < 2:
            _info[_t].append(CORR[_corr])
        for _blank in range(16):
            _eb = TRANSP[_blank] if _trans else _blank
            for _q in NEIGH[_blank]:
                _eq = TRANSP[_q] if _trans else _q
                _idx = _t * 256 + _blank * 16 + _q
                _deltas[_ri][_idx] = ((_tr[_eb] - _tr[_eq]) << (4 * _si)) \
                    << (20 * _gi)
                if _ri < 2:
                    _corrblank[_ri][_idx] = _tr[_eq] << 20
INFO = [tuple(x) if x else None for x in _info]
MOVE = [None] * (16 * 256)
for _t in range(1, 16):
    for _blank in range(16):
        for _q in NEIGH[_blank]:
            _idx = _t * 256 + _blank * 16 + _q
            MOVE[_idx] = (_deltas[0][_idx], _deltas[1][_idx],
                          _deltas[2][_idx], _deltas[3][_idx],
                          _manh(_t, _blank) - _manh(_t, _q),
                          _corrblank[0][_idx], _corrblank[1][_idx])
del _deltas, _corrblank, _info

# Bucket frontier, reused across boards: index f*128 + h, each bucket a
# stack of nodes.  masks[f] has bit h set exactly when bucket (f, h) is
# non-empty, which also lets us clear the frontier after each board.
BUCKETS = [[] for _ in range(128 * 128)]


def _init_reading(trans, groups, pos, blank, manh):
    """Codepack, per-group values and bound h for one reading."""
    if trans:
        epos = [0] * 16
        for t in range(1, 16):
            epos[TMAP[t]] = TRANSP[pos[t]]
        eblank = TRANSP[blank]
    else:
        epos = pos
        eblank = blank
    cp = 0
    vals = []
    for gi, (tiles, tab, tr, corr) in enumerate(groups):
        code = 0
        for si, t in enumerate(tiles):
            code |= tr[epos[t]] << (4 * si)
        cp |= code << (20 * gi)
        v = TABLES[tab][code]
        if corr >= 0:
            fc = code | (tr[eblank] << 20)
            v += ((CORR[corr][fc >> 3] >> (fc & 7)) & 1) * 2
        vals.append(v)
    return cp, vals, manh + sum(vals)


def solve(board):
    """Minimum number of single-tile slides solving one board."""
    pos = [0] * 16
    b = 0
    manh = 0
    for cell, t in enumerate(board):
        pos[t] = cell
        b |= t << (4 * cell)
        if t:
            manh += _manh(t, cell)
    blank = pos[0]
    cp1, v1, h1 = _init_reading(False, CLUSTERS, pos, blank, manh)
    cp2, v2, h2 = _init_reading(True, CLUSTERS, pos, blank, manh)
    cp3, v3, h3 = _init_reading(False, FRAME, pos, blank, manh)
    cp4, v4, h4 = _init_reading(True, FRAME, pos, blank, manh)
    h = max(h1, h2, h3, h4)
    if h == 0:
        return 0
    vp = 0
    for ri, vals in enumerate((v1, v2, v3, v4)):
        for gi, v in enumerate(vals):
            vp |= v << (5 * (3 * ri + gi))
    hp = h1 | (h2 << 7) | (h3 << 14) | (h4 << 21)

    buckets = BUCKETS
    masks = [0] * 128
    buckets[h * 128 + h].append((b, blank, -1, cp1, cp2, cp3, cp4,
                                  vp, hp, 0))
    masks[h] = 1 << h
    best = {b: 0}
    best_get = best.get
    neigh = NEIGH_EXCL
    move = MOVE
    info = INFO
    goal = GOAL
    f = h
    answer = None
    while answer is None:
        while not masks[f]:
            f += 1
        m = masks[f]
        hh = (m & -m).bit_length() - 1
        bk = buckets[f * 128 + hh]
        b, blank, prev, cp1, cp2, cp3, cp4, vp, hp, g = bk.pop()
        if not bk:
            masks[f] &= ~(1 << hh)
        if best_get(b, 999) < g:
            continue
        if b == goal:
            answer = g
            break
        ng = g + 1
        h1 = hp & 127
        h2 = (hp >> 7) & 127
        h3 = (hp >> 14) & 127
        h4 = hp >> 21
        for q in neigh[blank][prev + 1]:
            t = (b >> (4 * q)) & 15
            nb = b - (t << (4 * q)) + (t << (4 * blank))
            if best_get(nb, 999) <= ng:
                continue
            d1, d2, d3, d4, dm, cb1, cb2 = move[t * 256 + blank * 16 + q]
            (tab1, cs1, vs1, corr1, tab2, cs2, vs2, corr2,
             tab3, cs3, vs3, tab4, cs4, vs4) = info[t]
            ncp1 = cp1 + d1
            code = (ncp1 >> cs1) & 1048575
            nv = tab1[code]
            fc = code | cb1
            nv += ((corr1[fc >> 3] >> (fc & 7)) & 1) * 2
            ov = (vp >> vs1) & 31
            nvp = vp + ((nv - ov) << vs1)
            nh1 = h1 + dm + nv - ov
            ncp2 = cp2 + d2
            code = (ncp2 >> cs2) & 1048575
            nv = tab2[code]
            fc = code | cb2
            nv += ((corr2[fc >> 3] >> (fc & 7)) & 1) * 2
            ov = (vp >> vs2) & 31
            nvp += (nv - ov) << vs2
            nh2 = h2 + dm + nv - ov
            ncp3 = cp3 + d3
            nv = tab3[(ncp3 >> cs3) & 1048575]
            ov = (vp >> vs3) & 31
            nvp += (nv - ov) << vs3
            nh3 = h3 + dm + nv - ov
            ncp4 = cp4 + d4
            nv = tab4[(ncp4 >> cs4) & 1048575]
            ov = (vp >> vs4) & 31
            nvp += (nv - ov) << vs4
            nh4 = h4 + dm + nv - ov
            best[nb] = ng
            nh = nh1
            if nh2 > nh:
                nh = nh2
            if nh3 > nh:
                nh = nh3
            if nh4 > nh:
                nh = nh4
            nf = ng + nh
            buckets[nf * 128 + nh].append(
                (nb, q, blank, ncp1, ncp2, ncp3, ncp4, nvp,
                 nh1 | (nh2 << 7) | (nh3 << 14) | (nh4 << 21), ng))
            masks[nf] |= 1 << nh
            if nf < f:
                f = nf
    # Clear the leftover frontier so the buckets can be reused.
    for ff in range(128):
        m = masks[ff]
        while m:
            hh = (m & -m).bit_length() - 1
            buckets[ff * 128 + hh].clear()
            m &= m - 1
    return answer


def main():
    if len(sys.argv) >= 3:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        name = os.listdir('/input')[0]
        in_path = os.path.join('/input', name)
        out_path = os.path.join('/output', name[:-3] + '.out'
                                if name.endswith('.in') else name + '.out')
    with open(in_path, 'rb') as fh:
        nums = list(map(int, fh.read().split()))
    answers = [str(solve(nums[i:i + 16]))
               for i in range(0, len(nums), 16)]
    with open(out_path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(answers) + '\n')


if __name__ == '__main__':
    main()
