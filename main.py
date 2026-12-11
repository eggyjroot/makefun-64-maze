"""V37: stride S=C+1 bitboard BFS (avail^=, rebase), segment graph (DFS segold2 / Dial-A* seg2a by Jr<0.08-or-J<150), bucket A*, probe dispatch; offset parse; bib3 thin-frontier branch; gc off.
Bit p = r*S + (C-c). East neighbor = p-1, west = p+1, south = p+S, north = p-S.

Segment-engine rule, calibrated on a 1,670-maze set with per-engine timings:
segold2 (DFS tree walk) wins long-answer mazes (median answer 1161, Jr 0.061)
because it never scans buckets; seg2a (Dial bucket A*) wins short-answer /
many-junction mazes (median answer 133) because the bucket frontier prunes
the heap. Jr is the junction ratio and J the junction count of the segment
graph; the rule Jr<0.08 or J<150 -> segold2 captures most of the per-maze
segment-oracle gap (246.8ms vs 231.2ms solve-only on the calibration set)
at zero dispatch overhead. Dispatch rebuilds that probed more features were
measured slower end-to-end (probe cost in CPython eats the classification
gain), so the probe stays this cheap.
"""

import heapq

TABLE = bytes(49 if i in (46, 83, 69) else 48 for i in range(256))


def parse_all(data):
    """Return list of (R,C,body,s,e,M,S,sb,eb,flip). Offset-based."""
    nl = data.find(b'\n')
    T = int(data[:nl])
    pos = nl + 1
    out = []
    for _ in range(T):
        nl = data.find(b'\n', pos)
        hdr = data[pos:nl].split()
        R = int(hdr[0]); C = int(hdr[1])
        S = C + 1
        bs = nl + 1
        be = bs + R * S - 1
        body = data[bs:be]
        pos = be + 1
        rS, cS = divmod(body.find(83), S)
        rE, cE = divmod(body.find(69), S)
        flip = rS * 2 > R
        if flip:
            M = int(body.translate(TABLE), 2) << 1
            rSm = R - 1 - rS; rEm = R - 1 - rE
        else:
            rows = body.split(b'\n')
            M = int(b'\n'.join(rows[::-1]).translate(TABLE), 2) << 1
            rSm = rS; rEm = rE
        sb = rSm * S + (C - cS)
        eb = rEm * S + (C - cE)
        out.append((R, C, body, (rS, cS), (rE, cE), M, S, sb, eb, flip))
    return out


def bit1_reb(M, S, sb, eb, state=None, thin=True):
    if state is None:
        F = 1 << sb
        avail = M ^ F
        tb = 1 << eb
        d = 0
    else:
        F, avail, tb, d = state
    if F & tb:
        return d
    since = 0
    S8 = 8 * S
    while F:
        F = ((F << 1) | (F >> 1) | (F << S) | (F >> S)) & avail
        d += 1
        if F & tb:
            return d
        avail ^= F
        if not F:
            break
        F = ((F << 1) | (F >> 1) | (F << S) | (F >> S)) & avail
        d += 1
        if F & tb:
            return d
        avail ^= F
        if not F:
            break
        F = ((F << 1) | (F >> 1) | (F << S) | (F >> S)) & avail
        d += 1
        if F & tb:
            return d
        avail ^= F
        if not F:
            break
        F = ((F << 1) | (F >> 1) | (F << S) | (F >> S)) & avail
        d += 1
        if F & tb:
            return d
        avail ^= F
        since += 4
        if since >= 16:
            since = 0
            tz = (F & -F).bit_length() - 1
            if thin and d >= 32 and F.bit_length() - tz <= 2 * S and F.bit_count() <= 3:
                return (-2, (F, avail, tb, d))
            k = tz // S * S
            if k >= S8 and not (avail & ((1 << k) - 1)):
                F >>= k; avail >>= k; tb >>= k
    return -1


def bibfs(M, S, sb, eb, state=None):
    if state is None:
        Ff = 1 << sb; Fb = 1 << eb
        af = M ^ Ff; ab = M ^ Fb
        Vf = Ff; Vb = Fb
        df = db = 0
    else:
        Ff, af, Vf, df, Fb, ab, Vb, db = state
    while Ff and Fb:
        if df <= db:
            Nf = ((Ff << 1) | (Ff >> 1) | (Ff << S) | (Ff >> S)) & af
            df += 1
            if Nf & Vb:
                return df + db
            af ^= Nf; Vf |= Nf; Ff = Nf
        else:
            Nb = ((Fb << 1) | (Fb >> 1) | (Fb << S) | (Fb >> S)) & ab
            db += 1
            if Nb & Vf:
                return df + db
            ab ^= Nb; Vb |= Nb; Fb = Nb
    return -1


def _bib3_loop(R, S, maskN, Ff, af, df, offf, lowf, Fb, ab, db, offb, lowb,
               Fbf, sincef, sinceb, max_exp):
    """Strict alternation: expand forward iff df<=db. Frontier-frontier meet.
    Fbf = Fb in forward frame. Returns answer or (None, state) at max_exp."""
    exp = 0
    while True:
        if df <= db:
            Nf = ((Ff << 1) | (Ff >> 1) | (Ff << S) | (Ff >> S)) & af
            df += 1
            if Nf & Fbf:
                return df + db
            af ^= Nf; Ff = Nf
            if not Nf:
                return -1
            exp += 1
            if max_exp is not None and exp >= max_exp:
                return (None, (Ff, af, df, offf, Fb, ab, db, offb, Fbf, sincef, sinceb))
            sincef += 1
            if sincef >= 8:
                sincef = 0
                if lowf:
                    tz = (Ff & -Ff).bit_length() - 1
                    krows = tz // S
                    if krows >= 8 and not (af & ((1 << (krows * S)) - 1)):
                        k = krows * S
                        Ff >>= k; af >>= k; Fbf >>= k; offf -= krows
                else:
                    maxrow = (Ff.bit_length() - 1) // S
                    if maxrow <= R - 9 and not (af >> ((maxrow + 1) * S)):
                        krows = (R - 1) - maxrow; k = krows * S
                        Ff <<= k; af = (af << k) & maskN; Fbf = (Fbf << k) & maskN
                        offf += krows
        else:
            Nb = ((Fb << 1) | (Fb >> 1) | (Fb << S) | (Fb >> S)) & ab
            db += 1
            sh = (offf - offb) * S
            Nbf = (Nb << sh) if sh > 0 else (Nb >> (-sh) if sh < 0 else Nb)
            if Nbf & Ff:
                return df + db
            ab ^= Nb; Fb = Nb; Fbf = Nbf
            if not Nb:
                return -1
            exp += 1
            if max_exp is not None and exp >= max_exp:
                return (None, (Ff, af, df, offf, Fb, ab, db, offb, Fbf, sincef, sinceb))
            sinceb += 1
            if sinceb >= 8:
                sinceb = 0
                if lowb:
                    tz = (Fb & -Fb).bit_length() - 1
                    krows = tz // S
                    if krows >= 8 and not (ab & ((1 << (krows * S)) - 1)):
                        k = krows * S
                        Fb >>= k; ab >>= k; offb -= krows
                else:
                    maxrow = (Fb.bit_length() - 1) // S
                    if maxrow <= R - 9 and not (ab >> ((maxrow + 1) * S)):
                        krows = (R - 1) - maxrow; k = krows * S
                        Fb <<= k; ab = (ab << k) & maskN; offb += krows


def bib3(R, M, S, sb, eb, rbS, rbE, max_exp=None):
    maskN = (1 << (R * S)) - 1
    Ff = 1 << sb; Fb = 1 << eb
    return _bib3_loop(R, S, maskN, Ff, M ^ Ff, 0, 0, rbS * 2 < R,
                      Fb, M ^ Fb, 0, 0, rbE * 2 < R, Fb, 0, 0, max_exp)


def seg_solve(R, C, M, S, sb, eb, s_m, e_m):
    """Segment graph: row jumps via small ints, column jumps via row scans."""
    ee = M << 1; ww = M >> 1; nn = M << S; ss = M >> S
    straight = M & ((ee & ww & ~nn & ~ss) | (nn & ss & ~ee & ~ww))
    nodes = (M & ~straight) | (1 << sb) | (1 << eb)
    unit = (1 << S) - 1
    rowM = [(M >> (r * S)) & unit for r in range(R)]
    rownodes = [(nodes >> (r * S)) & unit for r in range(R)]
    N = R * S
    dist = [-1] * N
    dist[sb] = 0
    stack = [(sb, sb // S, sb % S, -1)]
    cycle = False
    while stack and not cycle:
        k, r, o, parent = stack.pop()
        g = dist[k]
        rn = rownodes[r]; rm = rowM[r]
        obit = 1 << o
        # east (offset decreasing)
        v = rn & (obit - 1)
        if v:
            no = v.bit_length() - 1
            segm = ((1 << (o - no - 1)) - 1) << (no + 1)
            if rm & segm == segm:
                nk = r * S + no
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True; break
                    dist[nk] = g + o - no
                    stack.append((nk, r, no, k))
        # west (offset increasing)
        v = rn >> (o + 1)
        if v:
            no = (v & -v).bit_length() - 1 + o + 1
            segm = ((1 << (no - o - 1)) - 1) << (o + 1)
            if rm & segm == segm:
                nk = r * S + no
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True; break
                    dist[nk] = g + no - o
                    stack.append((nk, r, no, k))
        # south (scan rows down)
        rr = r + 1
        while rr < R and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True
                    else:
                        dist[nk] = g + rr - r
                        stack.append((nk, rr, o, k))
                break
            rr += 1
        if cycle:
            break
        # north (scan rows up)
        rr = r - 1
        while rr >= 0 and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True
                    else:
                        dist[nk] = g + r - rr
                        stack.append((nk, rr, o, k))
                break
            rr -= 1
    if not cycle:
        return dist[eb]
    # A* fallback
    er, ec = e_m
    dist = [-1] * N
    dist[sb] = 0
    heap = [(abs(s_m[0] - er) + abs(s_m[1] - ec), 0, sb)]
    push = heapq.heappush; pop = heapq.heappop
    while heap:
        f, g, k = pop(heap)
        if dist[k] != g:
            continue
        if k == eb:
            return g
        r, o = divmod(k, S)
        rn = rownodes[r]; rm = rowM[r]
        obit = 1 << o
        v = rn & (obit - 1)
        if v:
            no = v.bit_length() - 1
            segm = ((1 << (o - no - 1)) - 1) << (no + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + o - no
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(r - er) + abs(C - no - ec), ng, nk))
        v = rn >> (o + 1)
        if v:
            no = (v & -v).bit_length() - 1 + o + 1
            segm = ((1 << (no - o - 1)) - 1) << (o + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + no - o
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(r - er) + abs(C - no - ec), ng, nk))
        rr = r + 1
        while rr < R and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + rr - r
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(rr - er) + abs(C - o - ec), ng, nk))
                break
            rr += 1
        rr = r - 1
        while rr >= 0 and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + r - rr
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(rr - er) + abs(C - o - ec), ng, nk))
                break
            rr -= 1
    return -1


def astar_bucket(R, C, rows, s, e, cap):
    W2 = C + 2
    border = b'#' * W2
    parts = [border]
    for row in rows:
        parts.append(b'#' + row + b'#')
    parts.append(border)
    grid = b''.join(parts)
    sr, sc = s; er, ec = e
    si = (sr + 1) * W2 + (sc + 1)
    ei = (er + 1) * W2 + (ec + 1)
    erp = er + 1; ecp = ec + 1
    dist = [-1] * ((R + 2) * W2)
    dist[si] = 0
    fcur = abs(sr - er) + abs(sc - ec)
    cur = [si]
    nxt = []
    expansions = 0
    while True:
        if not cur:
            if not nxt:
                return -1
            cur, nxt = nxt, []
            fcur += 2
        idx = cur.pop()
        r, c = divmod(idx, W2)
        g = fcur - (abs(r - erp) + abs(c - ecp))
        if dist[idx] != g:
            continue
        if idx == ei:
            return g
        expansions += 1
        if expansions > cap:
            return None
        ng = g + 1
        ca = cur.append; na = nxt.append
        nb = idx + 1
        if grid[nb] != 35:
            d = dist[nb]
            if d < 0 or ng < d:
                dist[nb] = ng
                (ca if c < ecp else na)(nb)
        nb = idx - 1
        if grid[nb] != 35:
            d = dist[nb]
            if d < 0 or ng < d:
                dist[nb] = ng
                (ca if c > ecp else na)(nb)
        nb = idx + W2
        if grid[nb] != 35:
            d = dist[nb]
            if d < 0 or ng < d:
                dist[nb] = ng
                (ca if r < erp else na)(nb)
        nb = idx - W2
        if grid[nb] != 35:
            d = dist[nb]
            if d < 0 or ng < d:
                dist[nb] = ng
                (ca if r > erp else na)(nb)


def _seg_rows(R, M, S, nodes):
    unit = (1 << S) - 1
    rowM = [0] * R; rownodes = [0] * R
    x = M; y = nodes
    for r in range(R):
        rowM[r] = x & unit; x >>= S
        rownodes[r] = y & unit; y >>= S
    return rowM, rownodes


def segold2(R, C, M, S, sb, eb, nodes, s_m, e_m):
    """v27 seg_solve (DFS tree + heap A* fallback) with nodes param + iterative rows."""
    rowM, rownodes = _seg_rows(R, M, S, nodes)
    N = R * S
    dist = [-1] * N
    dist[sb] = 0
    stack = [(sb, sb // S, sb % S, -1)]
    cycle = False
    while stack and not cycle:
        k, r, o, parent = stack.pop()
        g = dist[k]
        rn = rownodes[r]; rm = rowM[r]
        obit = 1 << o
        v = rn & (obit - 1)
        if v:
            no = v.bit_length() - 1
            segm = ((1 << (o - no - 1)) - 1) << (no + 1)
            if rm & segm == segm:
                nk = r * S + no
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True; break
                    dist[nk] = g + o - no
                    stack.append((nk, r, no, k))
        v = rn >> (o + 1)
        if v:
            no = (v & -v).bit_length() - 1 + o + 1
            segm = ((1 << (no - o - 1)) - 1) << (o + 1)
            if rm & segm == segm:
                nk = r * S + no
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True; break
                    dist[nk] = g + no - o
                    stack.append((nk, r, no, k))
        rr = r + 1
        while rr < R and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True
                    else:
                        dist[nk] = g + rr - r
                        stack.append((nk, rr, o, k))
                break
            rr += 1
        if cycle:
            break
        rr = r - 1
        while rr >= 0 and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o
                if nk != parent:
                    if dist[nk] >= 0:
                        cycle = True
                    else:
                        dist[nk] = g + r - rr
                        stack.append((nk, rr, o, k))
                break
            rr -= 1
    if not cycle:
        return dist[eb]
    er, ec = e_m
    dist = [-1] * N
    dist[sb] = 0
    heap = [(abs(s_m[0] - er) + abs(s_m[1] - ec), 0, sb)]
    push = heapq.heappush; pop = heapq.heappop
    while heap:
        f, g, k = pop(heap)
        if dist[k] != g:
            continue
        if k == eb:
            return g
        r, o = divmod(k, S)
        rn = rownodes[r]; rm = rowM[r]
        obit = 1 << o
        v = rn & (obit - 1)
        if v:
            no = v.bit_length() - 1
            segm = ((1 << (o - no - 1)) - 1) << (no + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + o - no
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(r - er) + abs(C - no - ec), ng, nk))
        v = rn >> (o + 1)
        if v:
            no = (v & -v).bit_length() - 1 + o + 1
            segm = ((1 << (no - o - 1)) - 1) << (o + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + no - o
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(r - er) + abs(C - no - ec), ng, nk))
        rr = r + 1
        while rr < R and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + rr - r
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(rr - er) + abs(C - o - ec), ng, nk))
                break
            rr += 1
        rr = r - 1
        while rr >= 0 and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + r - rr
                d = dist[nk]
                if d < 0 or ng < d:
                    dist[nk] = ng
                    push(heap, (ng + abs(rr - er) + abs(C - o - ec), ng, nk))
                break
            rr -= 1
    return -1


def seg2a_solve(R, C, M, S, sb, eb, nodes, s_m, e_m):
    """Dial A* on segment graph, inline neighbors, early exit on eb pop."""
    if sb == eb:
        return 0
    rowM, rownodes = _seg_rows(R, M, S, nodes)
    N = R * S
    er, ec = e_m
    gdist = [-1] * N
    gdist[sb] = 0
    Cmax = R if R > C else C
    W = 2 * Cmax + 1
    buckets = [[] for _ in range(W)]
    h0 = abs(s_m[0] - er) + abs(s_m[1] - ec)
    buckets[h0 % W].append(sb)
    curf = h0
    INF = N + Cmax + 1
    while curf <= INF:
        bucket = buckets[curf % W]
        if not bucket:
            curf += 1
            continue
        k = bucket.pop()
        g = gdist[k]
        r, o = divmod(k, S)
        if g + abs(r - er) + abs(C - o - ec) != curf:
            continue
        if k == eb:
            return g
        rn = rownodes[r]; rm = rowM[r]
        obit = 1 << o
        v = rn & (obit - 1)
        if v:
            no = v.bit_length() - 1
            segm = ((1 << (o - no - 1)) - 1) << (no + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + o - no
                d = gdist[nk]
                if d < 0 or ng < d:
                    gdist[nk] = ng
                    buckets[(ng + abs(r - er) + abs(C - no - ec)) % W].append(nk)
        v = rn >> (o + 1)
        if v:
            no = (v & -v).bit_length() - 1 + o + 1
            segm = ((1 << (no - o - 1)) - 1) << (o + 1)
            if rm & segm == segm:
                nk = r * S + no; ng = g + no - o
                d = gdist[nk]
                if d < 0 or ng < d:
                    gdist[nk] = ng
                    buckets[(ng + abs(r - er) + abs(C - no - ec)) % W].append(nk)
        rr = r + 1
        while rr < R and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + rr - r
                d = gdist[nk]
                if d < 0 or ng < d:
                    gdist[nk] = ng
                    buckets[(ng + abs(rr - er) + abs(C - o - ec)) % W].append(nk)
                break
            rr += 1
        rr = r - 1
        while rr >= 0 and (rowM[rr] & obit):
            if rownodes[rr] & obit:
                nk = rr * S + o; ng = g + r - rr
                d = gdist[nk]
                if d < 0 or ng < d:
                    gdist[nk] = ng
                    buckets[(ng + abs(rr - er) + abs(C - o - ec)) % W].append(nk)
                break
            rr -= 1
    return -1


def _seg_engine(R, C, M, S, sb, eb, nodes, s, e, flip, J, Jr):
    sm, em = _seg_coords(R, s, e, flip)
    if Jr < 0.08 or J < 150:
        return segold2(R, C, M, S, sb, eb, nodes, sm, em)
    return seg2a_solve(R, C, M, S, sb, eb, nodes, sm, em)


def _thin_switch(R, C, s, e, M, S, sb, eb, flip, state):
    ee = M << 1; ww = M >> 1; nn = M << S; ss = M >> S
    straight = M & ((ee & ww & ~nn & ~ss) | (nn & ss & ~ee & ~ww))
    nodes = (M & ~straight) | (1 << sb) | (1 << eb)
    J = nodes.bit_count()
    Nopen = M.bit_count()
    if J / max(Nopen, 1) < 0.35 and Nopen / max(J, 1) > 4:
        return _seg_engine(R, C, M, S, sb, eb, nodes, s, e, flip, J, J / max(Nopen, 1))
    return bit1_reb(M, S, sb, eb, state=state, thin=False)


_IMASK_CACHE = {}


def _imask(R, S):
    key = (R, S)
    v = _IMASK_CACHE.get(key)
    if v is None:
        unit = (1 << S) - 1
        colbase = ((1 << (S * R)) - 1) // unit
        v = (unit - 1) * colbase
        _IMASK_CACHE[key] = v
    return v


def _seg_coords(R, s, e, flip):
    if flip:
        return (R - 1 - s[0], s[1]), (R - 1 - e[0], e[1])
    return s, e


def dispatch(R, C, body, s, e, M, S, sb, eb, flip):
    if sb == eb:
        return 0
    if R * C <= 900:
        r = bit1_reb(M, S, sb, eb)
        if isinstance(r, tuple):
            return _thin_switch(R, C, s, e, M, S, sb, eb, flip, r[1])
        return r
    Nopen = M.bit_count()
    E = (M & (M << 1)).bit_count() + (M & (M << S)).bit_count()
    if E < Nopen:
        # forest/tree: seg if corridor-shaped, else bit1 (thin-switch pointless)
        ee = M << 1; ww = M >> 1; nn = M << S; ss = M >> S
        straight = M & ((ee & ww & ~nn & ~ss) | (nn & ss & ~ee & ~ww))
        nodes = (M & ~straight) | (1 << sb) | (1 << eb)
        J = nodes.bit_count()
        if J / max(Nopen, 1) < 0.35 and Nopen / max(J, 1) > 4:
            return _seg_engine(R, C, M, S, sb, eb, nodes, s, e, flip, J, J / max(Nopen, 1))
        return bit1_reb(M, S, sb, eb, thin=False)
    # cyclic: probe both sides 4 layers
    Ff = 1 << sb; Fb = 1 << eb
    af = M ^ Ff; ab = M ^ Fb
    Vf = Ff; Vb = Fb
    df = db = 0
    for _ in range(4):
        Nf = ((Ff << 1) | (Ff >> 1) | (Ff << S) | (Ff >> S)) & af
        df += 1
        if Nf & Vb:
            return df + db
        af ^= Nf; Vf |= Nf; Ff = Nf
        if not Ff:
            return -1
        Nb = ((Fb << 1) | (Fb >> 1) | (Fb << S) | (Fb >> S)) & ab
        db += 1
        if Nb & Vf:
            return df + db
        ab ^= Nb; Vb |= Nb; Fb = Nb
        if not Fb:
            return -1
    fs = Ff.bit_count(); fe = Fb.bit_count()
    if min(fs, fe) <= 2 or fs + fe <= 8:
        ee = M << 1; ww = M >> 1; nn = M << S; ss = M >> S
        straight = M & ((ee & ww & ~nn & ~ss) | (nn & ss & ~ee & ~ww))
        nodes = (M & ~straight) | (1 << sb) | (1 << eb)
        J = nodes.bit_count()
        if J / max(Nopen, 1) < 0.35 and Nopen / max(J, 1) > 4:
            return _seg_engine(R, C, M, S, sb, eb, nodes, s, e, flip, J, J / max(Nopen, 1))
    if (min(fs, fe) <= 2 or (fs + fe <= 8 and R * C >= 6000)) and R * C >= 2000:
        rbS = R - 1 - s[0] if flip else s[0]
        rbE = R - 1 - e[0] if flip else e[0]
        maskN = (1 << (R * S)) - 1
        return _bib3_loop(R, S, maskN, Ff, af, df, 0, rbS * 2 < R,
                          Fb, ab, db, 0, rbE * 2 < R, Fb, 0, 0, None)
    if Nopen > 0.85 * R * C:
        imask = _imask(R, S)
        wallmask = imask ^ (M & imask)
        wadj = wallmask & ((wallmask << 1) | (wallmask >> 1) | (wallmask << S) | (wallmask >> S))
        if wadj.bit_count() < 0.5 * max(wallmask.bit_count(), 1):
            h0 = abs(s[0] - e[0]) + abs(s[1] - e[1])
            r = astar_bucket(R, C, body.split(b'\n'), s, e, cap=2 * h0 + 256)
            if r is not None:
                return r
            rbS = R - 1 - s[0] if flip else s[0]
            rbE = R - 1 - e[0] if flip else e[0]
            maskN = (1 << (R * S)) - 1
            return _bib3_loop(R, S, maskN, Ff, af, df, 0, rbS * 2 < R,
                              Fb, ab, db, 0, rbE * 2 < R, Fb, 0, 0, None)
    r = bit1_reb(M, S, sb, eb, state=(Ff, af, 1 << eb, df))
    if isinstance(r, tuple):
        return _thin_switch(R, C, s, e, M, S, sb, eb, flip, r[1])
    return r

def main():
    import gc; gc.disable()
    import os
    idir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    odir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = None
    for fn in os.listdir(idir):
        if fn.endswith('.in'):
            name = fn
            break
    if name is None:
        name = os.listdir(idir)[0]
    with open(os.path.join(idir, name), 'rb') as f:
        data = f.read()
    out = '\n'.join(str(dispatch(*m)) for m in parse_all(data)) + '\n'
    oname = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
    with open(os.path.join(odir, oname), 'wb') as f:
        f.write(out.encode())


main()
import os
os._exit(0)
