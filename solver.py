_PLAIN = (0, 1, 0, 0, 2, 10, 4, 40, 92, 352, 724, 2680, 14200)
_T5 = (0, 4, 7, 9, 10)
_T6 = (0, 5, 9, 12, 14, 15)
_Q1_9 = (28, 30, 47, 44, 54, 32, 44, 48, 44, 28, 38, 38, 36, 20, 40)
_Q1_10 = (64, 48, 65, 93, 92, 62, 91, 72, 89, 76, 61, 69, 68, 68, 44)
_Q1_11 = (96, 219, 209, 295, 346, 350, 220, 260, 251, 277, 226, 250, 247, 239, 270, 238, 208, 202, 178, 184, 216)


def _att_row(n, rq, cq):
  out = [0] * n
  cb = 1 << cq
  for r in range(n):
    if r == rq:
      out[r] = (1 << n) - 1
    else:
      dr = r - rq if r > rq else rq - r
      m = cb
      if cq >= dr: m |= 1 << (cq - dr)
      if cq + dr < n: m |= 1 << (cq + dr)
      out[r] = m
  return tuple(out)


def _solve_3fixed_12(r0, c0, r1, c1, r2, c2, a0, a1, a2, fm):
  rcols = 4095 ^ ((1 << c0) | (1 << c1) | (1 << c2))
  rs, ms, union = [], [], 0
  for r in range(12):
    if r == r0 or r == r1 or r == r2: continue
    m = rcols & ~(fm[r] | a0[r] | a1[r] | a2[r])
    if not m: return 0
    union |= m; rs.append(r); ms.append(m)
  if union != rcols: return 0
  if ms[8].bit_count() * ms[7].bit_count() * ms[6].bit_count() < ms[0].bit_count() * ms[1].bit_count() * ms[2].bit_count():
    rs.reverse(); ms.reverse()
    d01, d12, d23, d34, d45, d56, d67, d78 = rs[0]-rs[1], rs[1]-rs[2], rs[2]-rs[3], rs[3]-rs[4], rs[4]-rs[5], rs[5]-rs[6], rs[6]-rs[7], rs[7]-rs[8]
  else:
    d01, d12, d23, d34, d45, d56, d67, d78 = rs[1]-rs[0], rs[2]-rs[1], rs[3]-rs[2], rs[4]-rs[3], rs[5]-rs[4], rs[6]-rs[5], rs[7]-rs[6], rs[8]-rs[7]
  m0, m1, m2, m3, m4, m5, m6, m7, m8 = ms
  tot, x0 = 0, m0
  while x0:
    b0 = x0 & -x0; x0 ^= b0; rm1 = rcols ^ b0; l1, r_1 = b0 << d01, b0 >> d01
    x1 = rm1 & m1 & ~(l1 | r_1)
    while x1:
      b1 = x1 & -x1; x1 ^= b1; rm2 = rm1 ^ b1; l2, r_2 = (l1 | b1) << d12, (r_1 | b1) >> d12
      x2 = rm2 & m2 & ~(l2 | r_2)
      while x2:
        b2 = x2 & -x2; x2 ^= b2; rm3 = rm2 ^ b2; l3, r_3 = (l2 | b2) << d23, (r_2 | b2) >> d23
        x3 = rm3 & m3 & ~(l3 | r_3)
        while x3:
          b3 = x3 & -x3; x3 ^= b3; rm4 = rm3 ^ b3; l4, r_4 = (l3 | b3) << d34, (r_3 | b3) >> d34
          x4 = rm4 & m4 & ~(l4 | r_4)
          while x4:
            b4 = x4 & -x4; x4 ^= b4; rm5 = rm4 ^ b4; l5, r_5 = (l4 | b4) << d45, (r_4 | b4) >> d45
            x5 = rm5 & m5 & ~(l5 | r_5)
            while x5:
              b5 = x5 & -x5; x5 ^= b5; rm6 = rm5 ^ b5; l6, r_6 = (l5 | b5) << d56, (r_5 | b5) >> d56
              x6 = rm6 & m6 & ~(l6 | r_6)
              while x6:
                b6 = x6 & -x6; x6 ^= b6; rm7 = rm6 ^ b6
                if rm7 & (rm7 << d78): continue
                l7, r_7 = (l6 | b6) << d67, (r_6 | b6) >> d67
                y7 = rm7 & m7 & ~(l7 | r_7)
                if not y7: continue
                y8 = rm7 & m8 & ~((l7 << d78) | (r_7 >> d78))
                if y8 and (y7 | y8) == rm7: tot += 2 if y7 == y8 else 1
  return tot


def subtract_triples_12(pts, deg):
  k = len(pts)
  spts = [pts[i] for i in sorted(range(k), key=deg.__getitem__)]
  atts = [_att_row(12, r, c) for r, c in spts]
  sc = [0] * k
  for i in range(k - 1):
    ri, ci = spts[i]
    for j in range(i + 1, k):
      rj, cj = spts[j]
      if ri != rj and ci != cj and (ri - rj != ci - cj) and (ri - rj != cj - ci):
        sc[i] |= 1 << j
  fm, sub = [0] * 12, 0
  for t in range(k - 2):
    rt, ct = spts[t]; at = atts[t]; mi = sc[t]
    while mi:
      bi = mi & -mi; mi ^= bi; i = bi.bit_length() - 1; mj = sc[t] & sc[i]
      if mj:
        ri, ci = spts[i]; ai = atts[i]
        while mj:
          bj = mj & -mj; mj ^= bj; j = bj.bit_length() - 1; rj, cj = spts[j]
          sub += _solve_3fixed_12(rt, ct, ri, ci, rj, cj, at, ai, atts[j], fm)
    fm[rt] |= 1 << ct
  return sub


def solve_other(n, pts):
  k = len(pts)
  if n >= 9 and k <= 5:
    ans = _PLAIN[n]
    for r, c in pts:
      if r + r >= n: r = n - 1 - r
      if c + c >= n: c = n - 1 - c
      if r > c: r, c = c, r
      ans -= _Q1_11[_T6[r] + c] if n == 11 else (_Q1_10[_T5[r] + c] if n == 10 else _Q1_9[_T5[r] + c])
    if k == 1: return ans
    full = (1 << n) - 1
    atts = [_att_row(n, r, c) for r, c in pts]
    fm = [0] * n
    for i in range(k):
      ri, ci = pts[i]; ai = atts[i]
      for j in range(i + 1, k):
        rj, cj = pts[j]
        if ri != rj and ci != cj and (ri - rj != ci - cj) and (ri - rj != cj - ci):
          aj = atts[j]; rcols = full ^ ((1 << ci) | (1 << cj)); rs, ms, union, ok = [], [], 0, True
          for r in range(n):
            if r == ri or r == rj: continue
            m = rcols & ~(fm[r] | ai[r] | aj[r])
            if not m: ok = False; break
            union |= m; rs.append(r); ms.append(m)
          if not ok or union != rcols: continue
          ml = n - 2
          if ms[-1].bit_count() * ms[-2].bit_count() < ms[0].bit_count() * ms[1].bit_count():
            rs.reverse(); ms.reverse(); drs = [rs[x] - rs[x + 1] for x in range(ml - 1)]
          else:
            drs = [rs[x + 1] - rs[x] for x in range(ml - 1)]
          k2 = ml - 2; mp, mlast, dl = ms[k2], ms[ml - 1], drs[k2]
          def _d2(idx, rem, d1, d2):
            if idx == k2:
              if rem & (rem << dl): return 0
              y0 = rem & mp & ~(d1 | d2)
              if not y0: return 0
              y1 = rem & mlast & ~((d1 << dl) | (d2 >> dl))
              return (2 if y0 == y1 else 1) if (y1 and (y0 | y1) == rem) else 0
            av = rem & ms[idx] & ~(d1 | d2)
            if not av: return 0
            dr, ni, tot = drs[idx], idx + 1, 0
            while av: b = av & -av; av ^= b; tot += _d2(ni, rem ^ b, (d1 | b) << dr, (d2 | b) >> dr)
            return tot
          ans += _d2(0, rcols, 0, 0)
      fm[ri] |= 1 << ci
    return ans

  full = (1 << n) - 1
  free = [full] * n
  for r, c in pts: free[r] &= ~(1 << c)
  union = 0
  for m in free:
    if not m: return 0
    union |= m
  if union != full: return 0

  if n >= 9 and k * 5 >= n * n:
    s1s = tuple(n - 1 - r for r in range(n))
    fr = tuple(free)
    def _mrv(rrows, rcols, d1, d2, fr=fr, s1s=s1s):
      while True:
        rc = rrows.bit_count()
        if rc <= 2:
          if rc == 2:
            rb0 = rrows & -rrows; r0 = rb0.bit_length() - 1; r1 = (rrows ^ rb0).bit_length() - 1
            if rcols & (rcols << (r1 - r0)): return 0
            a0 = fr[r0] & rcols & ~((d1 >> s1s[r0]) | (d2 >> r0))
            if not a0: return 0
            a1 = fr[r1] & rcols & ~((d1 >> s1s[r1]) | (d2 >> r1))
            return (2 if a0 == a1 else 1) if (a1 and (a0 | a1) == rcols) else 0
          if rc == 1:
            r0 = rrows.bit_length() - 1
            return 1 if (fr[r0] & rcols & ~((d1 >> s1s[r0]) | (d2 >> r0))) else 0
          return 1
        brb = br = bav = un = 0; bcnt = 99; m = rrows; forced = False
        while m:
          rb = m & -m; m ^= rb; r = rb.bit_length() - 1
          av = fr[r] & rcols & ~((d1 >> s1s[r]) | (d2 >> r))
          if not av: return 0
          if not (av & (av - 1)):
            rrows ^= rb; rcols ^= av; d1 |= av << s1s[r]; d2 |= av << r; forced = True; break
          un |= av; c = av.bit_count()
          if c < bcnt: bcnt, brb, br, bav = c, rb, r, av
        if forced: continue
        if un != rcols: return 0
        break
      nrows, s1, tot, av = rrows ^ brb, s1s[br], 0, bav
      while av: b = av & -av; av ^= b; tot += _mrv(nrows, rcols ^ b, d1 | (b << s1), d2 | (b << br))
      return tot
    return _mrv(full, full, 0, 0)

  tr = [0] * n
  for r in range(n):
    m, br = free[r], 1 << r
    while m: b = m & -m; m ^= b; tr[b.bit_length() - 1] |= br
  f, bsc = free, (10**9, 10**9)
  for cand in (free, free[::-1], tr, tr[::-1]):
    sc = (cand[0].bit_count() * cand[1].bit_count() * cand[2].bit_count(), cand[3].bit_count() if n > 3 else 0)
    if sc < bsc: bsc, f = sc, cand
  n2 = n - 2; fn2, fn1 = f[n2], f[n - 1]
  def _dfs(r, rem, d1, d2):
    if r == n2:
      if rem & (rem << 1): return 0
      a0 = rem & fn2 & ~(d1 | d2)
      if not a0: return 0
      a1 = rem & fn1 & ~((d1 << 1) | (d2 >> 1))
      return (2 if a0 == a1 else 1) if (a1 and (a0 | a1) == rem) else 0
    av = rem & f[r] & ~(d1 | d2)
    if not av: return 0
    nr, tot = r + 1, 0
    while av: b = av & -av; av ^= b; tot += _dfs(nr, rem ^ b, (d1 | b) << 1, (d2 | b) >> 1)
    return tot

  def _rev(mask):
    rv = 0
    for i in range(n):
      if (mask >> i) & 1: rv |= 1 << (n - 1 - i)
    return rv

  if n >= 4 and all(f[r] == _rev(f[r]) for r in range(n)):
    half = n >> 1; av0 = f[0] & ((1 << half) - 1); tot = 0
    while av0: b = av0 & -av0; av0 ^= b; tot += _dfs(1, full ^ b, b << 1, b >> 1)
    tot <<= 1
    if (n & 1) and (f[0] & (1 << half)):
      mid = 1 << half; tot += _dfs(1, full ^ mid, mid << 1, mid >> 1)
    return tot
  return _dfs(0, full, 0, 0)
