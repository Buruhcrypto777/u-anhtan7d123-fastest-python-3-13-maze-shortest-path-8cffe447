"""Fastest shortest-path solver for a file holding one or more mazes.

Input contract (one test per run): the single file ``/input/<id>.in``
holds at least one rectangular maze; mazes are separated by exactly one
blank line and there is no count header.  Cells are ``#`` (wall), ``.``
(free), and exactly one ``S`` and one ``E`` on different cells.  Moves go
four ways, never wrap around an edge, and no wall border is guaranteed.
For every maze, in file order, one line is written to
``/output/<id>.out``: the fewest moves from ``S`` to ``E``, or ``-1``
when no route exists.

Method: bidirectional breadth-first search, one whole level at a time,
always growing the currently smaller frontier.  The maze bytes are kept
as a flat ``bytearray`` whose rows keep their newline separators, with
one padding row added above and below.  A newline byte is neither a
free cell nor a visited mark, so it acts as the left and right wall of
every row: stepping off one edge lands on a newline instead of wrapping
to the next row, and the padding rows absorb steps off the top and
bottom.  That makes every neighbour of a frontier cell a plain offset
(``-stride``, ``+stride``, ``-1``, ``+1``) with no bounds checks and no
per-row rebuilding of the grid.  Visited cells are overwritten in place
with mark ``1`` (from ``S``) or ``2`` (from ``E``); frontiers are plain
lists of flat positions, so each cell is enqueued at most once and no
distance array is needed.

Why the first touch is optimal: let ``df``/``db`` be the radii of the
two visited balls before a level is expanded.  The balls are disjoint
(otherwise the search would already have stopped), so along any
shortest ``S``-``E`` route of length ``D`` some cell would lie in both
balls if ``df + db >= D``; hence ``df + db < D``.  Expanding one side
to radius ``df + 1`` and touching the other ball gives a route of
length at most ``df + 1 + db``, so ``D = df + 1 + db`` exactly.  The
same argument holds whichever side grows, which is why expanding the
smaller frontier -- even many levels in a row -- stays correct.  If a
frontier empties, that side's whole component was explored without
reaching the other endpoint, so the answer is ``-1``.

Two exact shortcuts run before the search, both decided by C-speed byte
scans: a maze with no wall at all is answered by the Manhattan distance
(a monotone route always fits inside the rectangle), and so is a maze
where ``S`` and ``E`` share a row or column with no wall between them
(the straight segment meets the Manhattan lower bound).  Frontier lists
are recycled between levels instead of reallocated, which matters in
long corridors where almost every level holds a single cell.  A
single-cell frontier is walked directly along its corridor -- each step
is still one BFS level, so the optimality argument is unchanged --
until it branches, dies, or touches the other ball.

Only the standard library is used and no network is touched.  For local
testing only, the environment variables ``MAKEFUN_MAZE_INPUT`` and
``MAKEFUN_MAZE_OUTPUT`` may point at explicit files; without them the
``/input/<id>.in`` -> ``/output/<id>.out`` behaviour above is used.
"""

import os

__all__ = ["solve_bytes", "main"]


def _solve_chunk(chunk):
    """Return the shortest S->E move count for one maze, or -1."""
    newline = chunk.find(10)
    width = newline if newline >= 0 else len(chunk)
    stride = width + 1  # row length plus its newline separator

    start = chunk.find(83)  # 'S'
    goal = chunk.find(69)  # 'E'

    start_row, start_col = divmod(start, stride)
    goal_row, goal_col = divmod(goal, stride)
    if 35 not in chunk:  # no '#': Manhattan distance is reachable
        return abs(start_row - goal_row) + abs(start_col - goal_col)
    if start_row == goal_row:
        lo, hi = (start, goal) if start < goal else (goal, start)
        if 35 not in chunk[lo : hi + 1]:
            return hi - lo
    elif start_col == goal_col:
        lo, hi = (start, goal) if start < goal else (goal, start)
        if 35 not in chunk[lo : hi + 1 : stride]:
            return (hi - lo) // stride

    pad = b"#" * stride
    grid = bytearray(b"".join((pad, chunk, b"\n", pad)))
    start += stride
    goal += stride
    grid[start] = 1
    grid[goal] = 2

    front_f = [start]
    front_b = [goal]
    spare_f = []
    spare_b = []
    len_f = 1
    len_b = 1
    dist_f = 0
    dist_b = 0

    while len_f and len_b:
        # Grow the smaller frontier; on a tie grow the shallower side so
        # the two radii stay balanced in uniform corridors.
        if len_f < len_b or (len_f == len_b and dist_f <= dist_b):
            if len_f == 1:
                # Walk the corridor: successive one-cell levels with no
                # list traffic.  Stop at a branch, a dead end, or a touch.
                pos = front_f[0]
                while True:
                    count = 0
                    nxt_pos = -1
                    nb = pos - stride
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 2:
                        return dist_f + 1 + dist_b
                    nb = pos + stride
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 2:
                        return dist_f + 1 + dist_b
                    nb = pos - 1
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 2:
                        return dist_f + 1 + dist_b
                    nb = pos + 1
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 2:
                        return dist_f + 1 + dist_b
                    if count == 1:
                        grid[nxt_pos] = 1
                        dist_f += 1
                        pos = nxt_pos
                        continue
                    if count == 0:
                        return -1
                    nxt = spare_f
                    append = nxt.append
                    for nb in (pos - stride, pos + stride, pos - 1, pos + 1):
                        if grid[nb] == 46:
                            grid[nb] = 1
                            append(nb)
                    dist_f += 1
                    spare_f = front_f
                    front_f = nxt
                    spare_f.clear()
                    len_f = len(front_f)
                    break
                continue
            dist_f += 1
            total = dist_f + dist_b
            nxt = spare_f
            append = nxt.append
            for pos in front_f:
                nb = pos - stride
                cell = grid[nb]
                if cell == 46:  # '.'
                    grid[nb] = 1
                    append(nb)
                elif cell == 2:
                    return total
                nb = pos + stride
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 1
                    append(nb)
                elif cell == 2:
                    return total
                nb = pos - 1
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 1
                    append(nb)
                elif cell == 2:
                    return total
                nb = pos + 1
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 1
                    append(nb)
                elif cell == 2:
                    return total
            spare_f = front_f
            front_f = nxt
            spare_f.clear()
            len_f = len(front_f)
        else:
            if len_b == 1:
                pos = front_b[0]
                while True:
                    count = 0
                    nxt_pos = -1
                    nb = pos - stride
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 1:
                        return dist_f + dist_b + 1
                    nb = pos + stride
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 1:
                        return dist_f + dist_b + 1
                    nb = pos - 1
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 1:
                        return dist_f + dist_b + 1
                    nb = pos + 1
                    cell = grid[nb]
                    if cell == 46:
                        count += 1
                        nxt_pos = nb
                    elif cell == 1:
                        return dist_f + dist_b + 1
                    if count == 1:
                        grid[nxt_pos] = 2
                        dist_b += 1
                        pos = nxt_pos
                        continue
                    if count == 0:
                        return -1
                    nxt = spare_b
                    append = nxt.append
                    for nb in (pos - stride, pos + stride, pos - 1, pos + 1):
                        if grid[nb] == 46:
                            grid[nb] = 2
                            append(nb)
                    dist_b += 1
                    spare_b = front_b
                    front_b = nxt
                    spare_b.clear()
                    len_b = len(front_b)
                    break
                continue
            dist_b += 1
            total = dist_f + dist_b
            nxt = spare_b
            append = nxt.append
            for pos in front_b:
                nb = pos - stride
                cell = grid[nb]
                if cell == 46:  # '.'
                    grid[nb] = 2
                    append(nb)
                elif cell == 1:
                    return total
                nb = pos + stride
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 2
                    append(nb)
                elif cell == 1:
                    return total
                nb = pos - 1
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 2
                    append(nb)
                elif cell == 1:
                    return total
                nb = pos + 1
                cell = grid[nb]
                if cell == 46:
                    grid[nb] = 2
                    append(nb)
                elif cell == 1:
                    return total
            spare_b = front_b
            front_b = nxt
            spare_b.clear()
            len_b = len(front_b)

    return -1


def solve_bytes(data):
    """Return the list of answers for every maze in ``data``."""
    if b"\r" in data:
        data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    if data[:1] == b"\n":  # not expected; a trailing newline is harmless
        data = data.lstrip(b"\n")
    if not data:
        return []
    return [
        _solve_chunk(chunk)
        for chunk in data.split(b"\n\n")
        if chunk and chunk != b"\n"
    ]


def main():
    in_path = os.environ.get("MAKEFUN_MAZE_INPUT")
    out_path = os.environ.get("MAKEFUN_MAZE_OUTPUT")
    if in_path is None:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
        names.sort()
        name = names[0]
        in_path = "/input/" + name
        if out_path is None:
            out_path = "/output/" + name[:-3] + ".out"
    elif out_path is None:
        out_path = "/output/result.out"

    with open(in_path, "rb") as handle:
        answers = solve_bytes(handle.read())

    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    text = "".join("%d\n" % answer for answer in answers)
    with open(out_path, "w", encoding="ascii", newline="\n") as handle:
        handle.write(text)


if __name__ == "__main__":
    main()
