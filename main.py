"""Maze shortest-path solver.

Each maze is solved by whichever search fits its shape, decided by a
short bidirectional breadth-first probe:

* no walls at all: the answer is the Manhattan distance;
* a narrow frontier that stays narrow (corridors, perfect mazes,
  serpentines): the probe simply keeps going as a bidirectional BFS
  over a padded byte grid, expanding the smaller frontier a level at
  a time;
* a wide frontier (open areas, rooms, lattices, random walls): A*
  with the Manhattan heuristic and a depth-first tie break, which
  walks almost straight to the exit when a near-monotone path exists;
* if A* starts wandering (its f value climbs well past the Manhattan
  distance, or it pops far more cells than the maze size justifies,
  as happens with a wall line that has no gap), it is abandoned for a
  bit-parallel BFS that widens the whole reached area one step at a
  time using Python integers as bit sets.

The grid is padded with a wall row above and below, and each row
keeps its newline as a guard column, so neighbour indices never wrap
around an edge and need no bounds checks.
"""

import os
from heapq import heappush, heappop

# Byte translation for the padded grid: walls and newlines become 1,
# open cells (including S and E) become 0.  The probe marks cells it
# reaches from S with 2 and cells it reaches from E with 3.
_STATE = bytes.maketrans(b"#\n.SE", b"\x01\x01\x00\x00\x00")
# Byte translation for the bit-parallel search: walls and newlines
# become the digit 0, open cells the digit 1, so int(..., 2) builds
# the open-cell mask in one C-level pass.
_BITS = bytes.maketrans(b"#\n.SE", b"00111")


def _bit_bfs(block, stride, s, e, manh):
    """Breadth-first search with the frontier held in one big int.

    Bit i of the mask (counting from the most significant end) is the
    cell at byte offset i in the block, so the four neighbours of a
    frontier are its shifts by 1 and by the row stride.  The newline
    guard column is a 0 bit, which stops left/right shifts wrapping
    onto the next row.  The search starts from whichever of S and E
    sits later in the file, so the frontier int stays small while it
    is still near that end.
    """
    total = len(block) + 1
    if s > e:
        start, goal = s, e
    else:
        start, goal = e, s
    frontier = 1 << (total - 1 - start)
    goal_bit = 1 << (total - 1 - goal)
    unvisited = int((block + b"\n").translate(_BITS), 2) ^ frontier
    dist = 0
    while frontier:
        frontier = (
            (frontier << 1)
            | (frontier >> 1)
            | (frontier << stride)
            | (frontier >> stride)
        ) & unvisited
        dist += 1
        # The goal cannot be reached before the Manhattan distance,
        # so the (full-width) test against goal_bit is skipped until
        # then; on open ground that is the very last level.
        if dist >= manh and frontier & goal_bit:
            return dist
        unvisited ^= frontier
    return -1


def _astar(state, stride, s, e, manh, pop_cap):
    """A* from s to e over the padded state grid.

    Heap entries pack (f, -g, cell) into a single int, so ties on f
    go to the deepest cell; on open ground that walks straight to E
    instead of flooding every cell with the same f.  Returns None if
    the search looks hopeless (f climbing past manh + 6 after a
    fair number of pops, or more pops than pop_cap), so the caller
    can fall back to the bit-parallel search.  A return of -1 means
    E is genuinely unreachable.
    """
    er, ec = divmod(e, stride)
    dist = [1000000000] * len(state)
    dist[s] = 0
    heap = [(manh << 38) | (524287 << 19) | s]
    row_lo = er * stride
    row_hi = row_lo + stride
    f_limit = manh + 6
    pops = 0
    while heap:
        key = heappop(heap)
        p = key & 524287
        d = 524287 - ((key >> 19) & 524287)
        if p == e:
            return d
        if d > dist[p]:
            continue
        pops += 1
        if pops > pop_cap or (pops > 1500 and (key >> 38) > f_limit):
            return None
        nd = d + 1
        h = (key >> 38) - d
        c = p % stride
        nb = p - 1
        if state[nb] != 1 and nd < dist[nb]:
            dist[nb] = nd
            hh = h - 1 if c > ec else h + 1
            heappush(heap, ((nd + hh) << 38) | ((524287 - nd) << 19) | nb)
        nb = p + 1
        if state[nb] != 1 and nd < dist[nb]:
            dist[nb] = nd
            hh = h - 1 if c < ec else h + 1
            heappush(heap, ((nd + hh) << 38) | ((524287 - nd) << 19) | nb)
        nb = p - stride
        if state[nb] != 1 and nd < dist[nb]:
            dist[nb] = nd
            hh = h - 1 if p >= row_hi else h + 1
            heappush(heap, ((nd + hh) << 38) | ((524287 - nd) << 19) | nb)
        nb = p + stride
        if state[nb] != 1 and nd < dist[nb]:
            dist[nb] = nd
            hh = h - 1 if p < row_lo else h + 1
            heappush(heap, ((nd + hh) << 38) | ((524287 - nd) << 19) | nb)
    return -1


def solve(block):
    """Fewest 4-direction moves from S to E in one maze, or -1."""
    nl = block.find(b"\n")
    width = nl if nl >= 0 else len(block)
    stride = width + 1
    s = block.find(83)
    e = block.find(69)
    sr, sc = divmod(s, stride)
    er, ec = divmod(e, stride)
    manh = abs(sr - er) + abs(sc - ec)
    if manh == 1 or b"#" not in block:
        return manh

    # Padded state grid; S and E shift down by one guard row.
    state = bytearray((b"#" * stride + block + b"\n" + b"#" * stride).translate(_STATE))
    ps = s + stride
    pe = e + stride
    state[ps] = 2
    state[pe] = 3
    fa = [ps]
    fb = [pe]
    da = db = 0
    small = len(block) <= 4000
    committed = False
    while fa and fb:
        if not committed:
            depth = da + db
            if small:
                if depth >= 12:
                    return _bit_bfs(block, stride, s, e, manh)
            elif len(fa) >= 20 or len(fb) >= 20:
                if depth <= 200:
                    break  # wide open area: hand over to A* / bit BFS
                committed = True
            elif depth >= 200:
                committed = True  # narrow for 200 levels: corridors
        if len(fa) <= len(fb):
            da += 1
            nf = []
            append = nf.append
            for p in fa:
                nb = p - 1
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return da + db
                nb = p + 1
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return da + db
                nb = p - stride
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return da + db
                nb = p + stride
                v = state[nb]
                if v == 0:
                    state[nb] = 2
                    append(nb)
                elif v == 3:
                    return da + db
            fa = nf
        else:
            db += 1
            nf = []
            append = nf.append
            for p in fb:
                nb = p - 1
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return da + db
                nb = p + 1
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return da + db
                nb = p - stride
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return da + db
                nb = p + stride
                v = state[nb]
                if v == 0:
                    state[nb] = 3
                    append(nb)
                elif v == 2:
                    return da + db
            fb = nf
    else:
        return -1

    # Wide frontier.  On a modest grid the bit-parallel search is
    # already cheap; on a large one A* usually walks straight there.
    if len(block) < 40000:
        return _bit_bfs(block, stride, s, e, manh)
    # A* reuses the probe's state grid: its 2/3 visited marks are
    # simply not walls, which is all A* checks.
    if len(state) >= 524288:
        return _bit_bfs(block, stride, s, e, manh)
    # Sparse walls with a wide frontier often mean one long barrier
    # (a wall line, a staircase, a closed rectangle); A* floods the
    # near side of those, so it gets a short leash there.  With
    # walls scattered everywhere it earns a longer one.
    sample = block[::997]
    if sample.count(35) * 20 < len(sample):
        pop_cap = max(4000, 6 * manh)
    else:
        pop_cap = max(6000, 20 * manh)
    ans = _astar(state, stride, ps, pe, manh, pop_cap)
    if ans is None:
        return _bit_bfs(block, stride, s, e, manh)
    return ans


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = []
    if data:
        for block in data.split(b"\n\n"):
            if block:
                answers.append(str(solve(block)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
