# 0/1 Knapsack Blitz solver — exact, adaptive, pure-stdlib Python.
#
# Reads the batch from /input/<id>.in, writes one answer per case to
# /output/<id>.out.  No stdin/stdout use, no network, no third-party code.
#
# Method, per case (after dropping unusable and zero-value items):
#   * everything fits            -> sum of values
#   * many items sharing a weight -> per weight class only the W//w most
#     valuable can ever be taken (a solution holds at most W//w of them)
#   * LP core reduction          -> sort by value/weight; the fractional
#     (LP) bound and a greedy lower bound leave a gap G; an item whose
#     reduced cost exceeds G is fixed in or out, exactly (integer
#     arithmetic only).  On random data this leaves a small core.
#   * meet in the middle         -> only where a DP row would be huge
#     (neither DP fits, or the capacity is enormous for the item count)
#   * both DPs fit               -> the cheaper by packed-int size
#   * only one DP fits           -> that one
#   * otherwise (cannot happen under the stated bounds) -> Pareto frontier
#
# The SWAR DP packs one DP row into a single Python int, one fixed-width
# field per capacity (or per value).  All updates are then a handful of
# C-implemented big-int ops (add / shift / and / or / sub) per item, with a
# guard bit per field so field-wise max/min never leaks across fields.

import os
from bisect import bisect_right

# ---------------------------------------------------------------- SWAR bits

def _spread(g, k):
    # Spread each field's guard bit (bit k-1) down over the whole field.
    # Any shifts summing to k-1 work: a bit never crosses a field boundary
    # while the covered span stays inside the field.
    s = g
    rem = k - 1
    sh = 1
    while rem > 0:
        j = sh if sh < rem else rem
        s |= s >> j
        rem -= j
        sh <<= 1
    return s


def _cap_dp(items, W, sumV):
    # dp[c] = max value with weight <= c, packed, one field per capacity.
    nF = W + 1
    k = sumV.bit_length() + 1
    R = ((1 << (k * nF)) - 1) // ((1 << k) - 1)  # 1 at each field's LSB
    H = R << (k - 1)                              # guard bit per field
    Lm = R * ((1 << (k - 1)) - 1)                # low k-1 bits per field
    MASK = (1 << (k * nF)) - 1
    dp = 0
    for w, v in items:
        # b[c] = dp[c-w] + v for c >= w, 0 below (adding v before the shift
        # keeps the low fields zero; dp[c-w]+v <= sumV < 2**(k-1), so no
        # field ever overflows into its neighbour).
        b = ((dp + R * v) << (w * k)) & MASK
        # t's guard bit is set exactly where dp >= b (no borrows cross a
        # field: dp + guard - b stays inside [1, 2**k) per field).
        t = (dp | H) - b
        s = _spread(t & H, k)
        dp = b + ((t & Lm) & s)  # max(dp, b), field by field
    return (dp >> (W * k)) & ((1 << k) - 1)


def _val_dp(items, W, sumV):
    # f[x] = min weight to reach value exactly x (INF when unreachable).
    nF = sumV + 1
    maxw = 0
    for w, _ in items:
        if w > maxw:
            maxw = w
    k = (W if W > maxw else maxw).bit_length() + 3
    R = ((1 << (k * nF)) - 1) // ((1 << k) - 1)
    H = R << (k - 1)
    Lm = R * ((1 << (k - 1)) - 1)
    MASK = (1 << (k * nF)) - 1
    INF = (1 << (k - 1)) - 1 - maxw  # INF + any w stays < 2**(k-1); INF > W
    INFpat = R * INF
    f = INFpat - INF  # field 0 = 0, the rest INF
    for w, v in items:
        # g[x] = f[x-v] + w for x >= v, INF below (the low fields of the
        # shift are zero, so they are filled with INF explicitly).
        g = (((f + R * w) << (v * k)) & MASK) | (INFpat & ((1 << (v * k)) - 1))
        t = (f | H) - g
        s = _spread(t & H, k)
        f = f - ((t & Lm) & s)  # min(f, g), field by field
    # Largest x with f[x] <= W: the guard bit of (W - f) is set exactly
    # there; the highest set guard bit names that x.
    t = ((R * W) | H) - f
    return ((t & H).bit_length() - 1 - (k - 1)) // k


def _mitm(items, W):
    h = len(items) // 2
    subs = [(0, 0)]
    for w, v in items[:h]:
        subs += [(a + w, b + v) for a, b in subs if a + w <= W]
    subs.sort()
    lw = []
    lv = []
    best = -1
    for a, b in subs:
        if b > best:
            best = b
            lw.append(a)
            lv.append(b)
    subs = [(0, 0)]
    for w, v in items[h:]:
        subs += [(a + w, b + v) for a, b in subs if a + w <= W]
    ans = 0
    for a, b in subs:
        t = b + lv[bisect_right(lw, W - a) - 1]
        if t > ans:
            ans = t
    return ans


def _frontier(items, W):
    # Exact Pareto-frontier DP; only a safety net for inputs outside the
    # four stated bounds (which the rules say never happen).
    F = [(0, 0)]
    for w, v in items:
        new = [(a + w, b + v) for a, b in F if a + w <= W]
        merged = sorted(F + new)
        F = []
        best = -1
        for a, b in merged:
            if b > best:
                best = b
                F.append((a, b))
    return F[-1][1]


# ------------------------------------------------------- LP core reduction

def _ratio_sort(items):
    # Sort by value/weight descending.  Float keys order it in C speed;
    # an insertion pass with exact cross-multiplication repairs any
    # near-tied misordering, so the order is exactly by ratio.
    s = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    for i in range(1, len(s)):
        j = i
        while j > 0 and s[j - 1][1] * s[j][0] < s[j][1] * s[j - 1][0]:
            s[j - 1], s[j] = s[j], s[j - 1]
            j -= 1
    return s


def _core_reduce(items, W):
    # One round of LP reduced-cost fixing.  Returns (base, core, W2):
    # base is the value of items fixed in, core the items left undecided
    # at capacity W2.  An empty core means the case is solved (base).
    #   UB = ceil of the fractional-knapsack value, LB = greedy value,
    #   G = UB - LB, (wb, vb) = the break item (first, in ratio order,
    #   that does not fit).  Fix an item out when vb*w >= (v+G+1)*wb,
    #   fix it in (only if it precedes the break item) when
    #   (v-G-1)*wb >= vb*w.  All integer arithmetic; both tests are
    #   strict, so a fix holds for every optimal solution.
    s = _ratio_sort(items)
    cap = W
    tot = 0
    br = None
    for idx, (w, v) in enumerate(s):
        if w <= cap:
            cap -= w
            tot += v
        else:
            br = idx
            break
    if br is None:
        return sum(v for _, v in s), [], 0
    wb, vb = s[br]
    ub = tot + -(-vb * cap // wb)
    cap = W
    lb = 0
    for w, v in s:
        if w <= cap:
            cap -= w
            lb += v
    G = ub - lb
    if G <= 0:
        return lb, [], 0
    base = 0
    Wc = W
    core = []
    for idx, (w, v) in enumerate(s):
        if vb * w >= (v + G + 1) * wb:
            continue  # fixed out
        if idx < br and (v - G - 1) * wb >= vb * w:
            base += v  # fixed in
            Wc -= w
        else:
            core.append((w, v))
    return base, core, Wc


def _solve(ws, vs, W):
    if not ws:
        return 0
    if max(ws) <= W:
        if sum(ws) <= W:
            return sum(vs)
        items = [(w, v) for w, v in zip(ws, vs) if v > 0]
    else:
        items = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
    if not items:
        return 0
    n = len(items)
    if n == 1:
        return items[0][1]
    # Per weight class, at most W//w items can ever be taken, so keep only
    # the W//w most valuable of each class (valid: any solution's items of
    # one weight can be swapped for the class's best ones).  Only worth
    # the grouping cost when there are many items.
    if n > 300:
        items.sort()
        kept = []
        i = 0
        while i < n:
            w = items[i][0]
            j = i
            while j < n and items[j][0] == w:
                j += 1
            lim = W // w
            if j - i > lim:
                kept.extend(items[j - lim:j])
            else:
                kept.extend(items[i:j])
            i = j
        items = kept
        n = len(items)
        if n == 1:
            return items[0][1]
    base = 0
    Wc = W
    if 17 <= n <= 2000 and n * W > 5000:
        base, items, Wc = _core_reduce(items, W)
        # The fixed-in items consumed W - Wc capacity, so core items
        # heavier than what is left can never be taken.
        items = [it for it in items if it[0] <= Wc]
        if not items:
            return base
        n = len(items)
        if n == 1:
            return base + items[0][1]
    wsum = 0
    vsum = 0
    maxw = 0
    for w, v in items:
        wsum += w
        vsum += v
        if w > maxw:
            maxw = w
    if wsum <= Wc:
        return base + vsum
    nW = n * Wc
    nV = n * vsum
    # Pick the cheapest exact method by estimated cost (ns-ish): a SWAR
    # DP item costs ~19 big-int ops over its packed row (~1 ns per
    # 30-bit limb); meet in the middle costs ~2 us per subset of a half.
    # The old shortcut "n <= 30 and Wc > 100000 -> MITM" was wrong: it
    # fired even when the value DP fit and was ~50x cheaper (f05 group b).
    k_cap = vsum.bit_length() + 1
    k_val = (Wc if Wc > maxw else maxw).bit_length() + 3
    cap_c = n * 19 * (Wc * k_cap) // 30 if nW <= 2000000 else None
    val_c = n * 19 * (vsum * k_val) // 30 if nV <= 2000000 else None
    mitm_c = (1 << (n // 2)) * 2000 if n <= 30 else None
    best = None
    if cap_c is not None:
        best = (cap_c, 0)
    if val_c is not None and (best is None or val_c < best[0]):
        best = (val_c, 1)
    if mitm_c is not None and (best is None or mitm_c < best[0]):
        best = (mitm_c, 2)
    if best is None:
        return base + _frontier(items, Wc)
    if best[1] == 0:
        return base + _cap_dp(items, Wc, vsum)
    if best[1] == 1:
        return base + _val_dp(items, Wc, vsum)
    return base + _mitm(items, Wc)


def main():
    names = os.listdir('/input')
    name = names[0]
    for nm in names:
        if nm.endswith('.in'):
            name = nm
            break
    with open('/input/' + name, 'rb') as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    i = 1
    out = []
    ap = out.append
    for _ in range(t):
        N = nums[i]
        W = nums[i + 1]
        i += 2
        if N:
            ws = nums[i:i + 2 * N:2]
            vs = nums[i + 1:i + 2 * N:2]
            i += 2 * N
            ap(str(_solve(ws, vs, W)))
        else:
            ap('0')
    cid = name[:-3] if name.endswith('.in') else name
    os.makedirs('/output', exist_ok=True)
    with open('/output/' + cid + '.out', 'w') as f:
        f.write('\n'.join(out))
        f.write('\n')


if __name__ == '__main__':
    main()
