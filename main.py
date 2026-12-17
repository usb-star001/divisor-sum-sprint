import os
import sys
from math import gcd, isqrt, prod

# --- small primes below 10000, primorial and chunks (built once) ---
def _primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i, v in enumerate(sieve) if v]

PRIMES = _primes_upto(9999)
PRIMORIAL = prod(PRIMES)
CHUNKS = []
_chunk = []
_bits = 0
for _p in PRIMES:
    _chunk.append(_p)
    _bits += _p.bit_length()
    if _bits >= 1024:
        CHUNKS.append((prod(_chunk), tuple(_chunk)))
        _chunk = []
        _bits = 0
if _chunk:
    CHUNKS.append((prod(_chunk), tuple(_chunk)))

# prime powers <= 10000 for Pollard p-1 stage 1, grouped in blocks
P1_POWERS = []
for _p in PRIMES:
    _q = _p
    while _q * _p <= 10000:
        _q *= _p
    P1_POWERS.append(_q)
P1_BLOCKS = []
for _i in range(0, len(P1_POWERS), 64):
    _blk = P1_POWERS[_i:_i + 64]
    P1_BLOCKS.append((prod(_blk), _blk))

MR7 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = MR7
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True

ODD_PRIME_EXPONENTS = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)

def perfect_power(n):
    bl = n.bit_length()
    for e in ODD_PRIME_EXPONENTS:
        if e >= bl:
            break
        r = int(round(n ** (1.0 / e)))
        if r < 2:
            continue
        # adjust around the float approximation
        p = pow(r, e)
        while p < n:
            r += 1
            p = pow(r, e)
        while p > n:
            r -= 1
            p = pow(r, e)
        if r > 1 and p == n:
            return r, e
    return None

def pminus1(n):
    """Pollard p-1 stage 1 (B=10000), incremental with block gcds.
    Returns a proper factor or None."""
    a = 2
    for block_prod, blk in P1_BLOCKS:
        a_prev = a
        a = pow(a, block_prod, n)
        g = gcd(a - 1, n)
        if g == 1:
            continue
        if 1 < g < n:
            return g
        # g == n: refine inside the block, one prime power at a time
        a = a_prev
        for q in blk:
            a_step_prev = a
            a = pow(a, q, n)
            g = gcd(a - 1, n)
            if 1 < g < n:
                return g
            if g == n:
                # both orders divide at this prime power: step by its prime
                base = q
                for cand in PRIMES:
                    if q % cand == 0:
                        base = cand
                        break
                aa = a_step_prev
                e = 0
                qq = q
                while qq % base == 0:
                    qq //= base
                    e += 1
                for _ in range(e):
                    aa = pow(aa, base, n)
                    g = gcd(aa - 1, n)
                    if 1 < g < n:
                        return g
                    if g == n:
                        return None
                return None
        return None
    return None

def brent_try(n, y0, c, max_evals):
    """One Pollard-Brent attempt. Returns a proper factor, or None if the
    evaluation cap is exceeded or this polynomial fails on n."""
    _gcd = gcd
    m = 256
    y = y0 % n
    if y == 0:
        y = 2
    r = 1
    q = 1
    g = 1
    x = y
    ys = y
    evals = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        evals += r
        if evals > max_evals:
            return None
        k = 0
        while k < r and g == 1:
            ys = y
            lim = m if m < r - k else r - k
            left = lim
            while left >= 4:
                y = (y * y + c) % n; q *= (x - y)
                y = (y * y + c) % n; q *= (x - y)
                y = (y * y + c) % n; q *= (x - y)
                y = (y * y + c) % n; q *= (x - y)
                q %= n
                left -= 4
            while left:
                y = (y * y + c) % n
                q = q * (x - y) % n
                left -= 1
            evals += lim
            if evals > max_evals:
                return None
            g = _gcd(q, n)
            k += m
        r <<= 1
        if r > (1 << 24):
            return None
    if g == n:
        g = 1
        steps = 0
        while g == 1 and steps < (1 << 24):
            ys = (ys * ys + c) % n
            g = _gcd(x - ys, n)
            steps += 1
    if 1 < g < n:
        return g
    return None

def brent_seq(n):
    """Pollard-Brent for one composite n. Returns a proper factor."""
    attempts = [(2 + (n % 97), 1 + ((n >> 16) % 1009)),
                (2, 1), (2, 2), (3, 2), (2, 3), (5, 3), (2, 5),
                (7, 5), (2, 7), (11, 7), (2, 11), (13, 11)]
    for y0, c in attempts:
        g = brent_try(n, y0, c, 1 << 24)
        if g is not None:
            return g
    # last resort: plain Floyd with a fresh constant (should not happen)
    return brent_seq_fallback(n)

QUICK_CAP = 2500

def brent_quick(n):
    """Capped Brent pass that splits off small factors cheaply.
    Returns a proper factor or None."""
    return brent_try(n, 2 + (n % 97), 1 + ((n >> 16) % 1009), QUICK_CAP)

def brent_seq_fallback(n):
    _gcd = gcd
    for c in range(1, 1000):
        x = 2
        y = 2
        g = 1
        steps = 0
        while g == 1 and steps < (1 << 24):
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            g = _gcd(x - y, n)
            steps += 1
        if 1 < g < n:
            return g
    raise RuntimeError("factorization failed")

def packed_brent(ns):
    """CRT-packed Pollard-Brent over a group of composites.
    Returns dict n -> proper factor."""
    _gcd = gcd
    remaining = list(ns)
    out = {}
    failed = []
    N = 1
    for n in remaining:
        N *= n
    c = 1 + ((N >> 16) % 1009)
    y = (2 + (N % 97)) % N
    r = 1
    q = 1
    x = y
    ys = y
    m = 128
    while remaining:
        x = y
        for _ in range(r):
            y = (y * y + c) % N
        k = 0
        while k < r and remaining:
            ys = y
            lim = m if m < r - k else r - k
            left = lim
            while left >= 4:
                y = (y * y + c) % N; q *= (x - y)
                y = (y * y + c) % N; q *= (x - y)
                y = (y * y + c) % N; q *= (x - y)
                y = (y * y + c) % N; q *= (x - y)
                q %= N
                left -= 4
            while left:
                y = (y * y + c) % N
                q = q * (x - y) % N
                left -= 1
            g = _gcd(q, N)
            if g != 1:
                if g == N:
                    gg = 1
                    steps = 0
                    while gg == 1 and steps < (1 << 24):
                        ys = (ys * ys + c) % N
                        gg = _gcd(x - ys, N)
                        steps += 1
                    if gg == N:
                        for n in remaining:
                            gi = _gcd(x - ys, n)
                            if 1 < gi < n:
                                out[n] = gi
                            elif gi == n:
                                failed.append(n)
                    else:
                        for n in remaining:
                            gi = _gcd(gg, n)
                            if 1 < gi < n:
                                out[n] = gi
                            elif gi == n:
                                failed.append(n)
                else:
                    for n in remaining:
                        gi = _gcd(g, n)
                        if 1 < gi < n:
                            out[n] = gi
                        elif gi == n:
                            failed.append(n)
                new_remaining = [n for n in remaining if n not in out and n not in failed]
                if len(new_remaining) == len(remaining):
                    failed.extend(remaining)
                    remaining = []
                    break
                remaining = new_remaining
                if remaining:
                    N = 1
                    for n in remaining:
                        N *= n
                    x %= N
                    y %= N
                    ys %= N
                    q = 1
            k += m
        r <<= 1
        if r > (1 << 23):
            failed.extend(remaining)
            remaining = []
    for n in failed:
        out[n] = brent_seq(n)
    return out

def batch_gcd_splits(vals):
    """Bernstein batch GCD: returns dict v -> proper factor for split values."""
    if len(vals) < 2:
        return {}
    P = prod(vals)
    splits = {}
    for v in vals:
        g = gcd(v, (P % (v * v)) // v)
        if 1 < g < v:
            splits[v] = g
        elif g == v:
            for u in vals:
                if u == v:
                    continue
                gg = gcd(v, u)
                if 1 < gg < v:
                    splits[v] = gg
                    break
    return splits

def sigma_all(xs):
    # distinct values, in first-seen order
    owners = {}
    order = []
    for x in xs:
        if x not in owners:
            owners[x] = len(order)
            order.append(x)
    factors = [dict() for _ in order]
    stack = []  # (value, owner, exp_mult)
    # strip small primes, collect residuals
    residuals = {}  # residual value -> list of (owner, mult)
    for idx, x in enumerate(order):
        if x == 1:
            continue
        n = x
        f = factors[idx]
        g = gcd(n, PRIMORIAL)
        if g > 1:
            gg = g
            for cprod, cprimes in CHUNKS:
                if gg == 1:
                    break
                cg = gcd(gg, cprod)
                if cg > 1:
                    for p in cprimes:
                        if cg % p == 0:
                            cnt = 0
                            while n % p == 0:
                                n //= p
                                cnt += 1
                            f[p] = cnt
                            cg //= p
                            gg //= p
                            if cg == 1:
                                break
        if n > 1:
            residuals.setdefault(n, []).append((idx, 1))
    # initial batch GCD over residuals
    while True:
        splits = batch_gcd_splits(list(residuals.keys()))
        if not splits:
            break
        for v, g in splits.items():
            own = residuals.pop(v)
            residuals.setdefault(g, []).extend(own)
            residuals.setdefault(v // g, []).extend(own)
    for v, own in residuals.items():
        for idx, mult in own:
            stack.append((v, idx, mult))
    hard = {}
    quick_done = set()
    p1_done = set()
    while stack or hard:
        while stack:
            v, idx, mult = stack.pop()
            if v == 1:
                continue
            if v < 100000000:
                # all prime factors >= 10000, so v is prime
                f = factors[idx]
                f[v] = f.get(v, 0) + mult
                continue
            r = isqrt(v)
            if r * r == v:
                stack.append((r, idx, mult * 2))
                continue
            if is_prime(v):
                f = factors[idx]
                f[v] = f.get(v, 0) + mult
                continue
            pp = perfect_power(v)
            if pp is not None:
                root, e = pp
                stack.append((root, idx, mult * e))
                continue
            hard.setdefault(v, []).append((idx, mult))
        if not hard:
            break
        # batch GCD among hard values
        splits = batch_gcd_splits(list(hard.keys()))
        if splits:
            for v, g in splits.items():
                own = hard.pop(v)
                for idx, mult in own:
                    stack.append((g, idx, mult))
                    stack.append((v // g, idx, mult))
            continue
        # quick capped Brent pass: splits off small factors cheaply
        split_any = False
        for v in list(hard.keys()):
            if v in quick_done:
                continue
            quick_done.add(v)
            g = brent_quick(v)
            if g is not None:
                own = hard.pop(v)
                for idx, mult in own:
                    stack.append((g, idx, mult))
                    stack.append((v // g, idx, mult))
                split_any = True
        if split_any:
            continue
        # Pollard p-1
        split_any = False
        for v in list(hard.keys()):
            if v in p1_done:
                continue
            p1_done.add(v)
            g = pminus1(v)
            if g is not None:
                own = hard.pop(v)
                for idx, mult in own:
                    stack.append((g, idx, mult))
                    stack.append((v // g, idx, mult))
                split_any = True
        if split_any:
            continue
        # Pollard-Brent (CRT-packed in groups of 4)
        vals = sorted(hard.keys(), key=lambda z: -z.bit_length())
        if len(vals) == 1:
            gmap = {vals[0]: brent_seq(vals[0])}
        else:
            gmap = {}
            for i in range(0, len(vals), 4):
                grp = vals[i:i + 4]
                if len(grp) == 1:
                    gmap[grp[0]] = brent_seq(grp[0])
                else:
                    gmap.update(packed_brent(grp))
        for v, g in gmap.items():
            own = hard.pop(v)
            for idx, mult in own:
                stack.append((g, idx, mult))
                stack.append((v // g, idx, mult))
    out = {}
    for idx, x in enumerate(order):
        if x == 1:
            out[x] = 1
            continue
        s = 1
        for p, e in factors[idx].items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        out[x] = s
    return [out[x] for x in xs]

def main():
    inp = None
    outp = None
    try:
        names = os.listdir("/input")
        ins = sorted(x for x in names if x.endswith(".in"))
        if ins:
            inp = "/input/" + ins[0]
            outp = "/output/" + ins[0][:-3] + ".out"
    except OSError:
        pass
    if inp is not None:
        with open(inp, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    n = nums[0]
    xs = nums[1:1 + n]
    res = sigma_all(xs)
    text = "\n".join(map(str, res))
    if res:
        text += "\n"
    if outp is not None:
        with open(outp, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
