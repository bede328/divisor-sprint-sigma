# SPDX-License-Identifier: 0BSD
"""Sigma(X) for up to 128 integers below 2^62.

Pipeline: primorial-gcd strip of primes < 1000, square check,
deterministic Miller-Rabin for < 2^64, short Fermat probe, capped
Pollard-Brent, grouped Pollard p-1 (stage 1, chunked, modulus
product), then full Pollard-Brent with fresh constants.
Deterministic; standard library only.
"""
import os
import sys
from math import gcd, isqrt

# --- small primes < 1000, grouped into primorial chunks -------------
_bs = bytearray(b"\x01") * 1000
for _i in range(2, 32):
    if _bs[_i]:
        _bs[_i * _i:1000:_i] = b"\x00" * len(range(_i * _i, 1000, _i))
_PRIMES = [i for i in range(2, 1000) if _bs[i]]
_CHUNKS = []
for _s in range(0, len(_PRIMES), 21):
    _grp = _PRIMES[_s:_s + 21]
    _prod = 1
    for _p in _grp:
        _prod *= _p
    _CHUNKS.append((_grp, _prod))
_PRIMORIAL = 1
for _grp, _prod in _CHUNKS:
    _PRIMORIAL *= _prod
del _bs, _i, _s, _grp, _prod, _p

# Tuning constants (measured locally, see commit history / bench notes).
_CAP_R = 384         # Brent phase-length cap before p-1 stage
_GROUP = 4           # p-1 modulus-product group size
_FERMAT = 256        # Fermat probe steps for close-factor products
_BATCH = 128         # Brent batch-gcd width


def is_prime(n):
    """Deterministic Miller-Rabin; n odd, no factor < 1000, n >= 10^6."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def brent(n, cap, c):
    """Pollard-Brent factor search. Returns a proper factor, or 0 if the
    phase cap is exceeded / this constant degenerates (g == n)."""
    y = 2
    r = 1
    q = 1
    g = 1
    ys = y
    batch = _BATCH
    while g == 1:
        x = y
        i = r
        while i >= 8:
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            i -= 8
        while i:
            y = (y * y + c) % n
            i -= 1
        k = 0
        while k < r:
            ys = y
            lim = batch if r - k > batch else r - k
            i = lim
            while i >= 8:
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                q = q * (x - y) % n
                i -= 1
            g = gcd(q, n)
            if g > 1:
                break
            k += lim
        r <<= 1
        if cap and r > cap:
            return 0
    if g == n:
        # Backtrack through the last batch one step at a time.
        for _ in range(batch + 8):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        else:
            return 0
    return g if g < n else 0


def fermat(n):
    """Short Fermat probe; proper factor or 0."""
    a = isqrt(n)
    if a * a < n:
        a += 1
    b2 = a * a - n
    for _ in range(_FERMAT):
        b = isqrt(b2)
        if b * b == b2:
            f = a - b
            if 1 < f < n:
                return f
        b2 += 2 * a + 1
        a += 1
    return 0


# Pollard p-1 stage-1 chunk exponents: lcm(1..B) ratios for
# B = 250, 1000, 4000, 8000, hardcoded so startup does no big products.
_P1_EXPS = tuple(int(h, 16) for h in (
    "39ee504ef578b80b9c4647eb77c059f162476052eb964b2336417b12dca76dcfd64987fabfb6093f940219480",
    "109177cd0b7472b6e4bc94f126c070f8a9a4399708aac6217f19ff46a7a00aacb603f66a77b7953297d7fcf1d8417a8488e8d0f15d9a3c7b0acb79424aeafe1078ec026f5bcb7abd48f181c60903b3be6aff843bc9310512a225afd5c23c3a0f6b8e351c56e90b5b3701ad28f18ab76279e9900cb426c44d336b87f1bb4527c1963129ceefac5dd4",
    "3f409973bdcac18a25c65fcc9eda32053f02db8ea88a949b7cc50b48fd6d3502fcd12c4a03facdf796bbec5c65fa50a6d5b1d68df547c65cbb042ec0e3297998dda01644aaccb9e71f0d1dede7c24937aa17b99d15ef4988911e18573240acf434ef4bdaeaf944d3289b222287e34b3d6dae13bdd9249a379f43999529bbc0de2500e36c433e62e394d901c3cba89676e324cb15d8524e29d46225aaf93c7b9cc4372a571e9d29d4cc280d0313417e5d4bad5a60f444692a43f89ca95116ca2f3932d2be94136cd4463251c1b134f7d622f83b0300f9eb445aedc546036aa1c58f53d4c17f0bd9a3933dafc9ab28228defa275a9fa3c8fad56221d04023689fd7d0c49f3f7d46265c6afaa74a41b98e5c9636b784e84922352e1261febc566dc6438ac319953a5457f3991df40a3e5a1f1c4a394e85d2711d7738e93398985d000b8fb62e1b858416895314daeff6f4c9ebddbe7b7b92104714246d4fc42252fce05535d1be16554986efb30ce9426eff0a29d59dfdece2b4d99996b10e0832e837abecd4cfd0a6cf4e2332e1e81c3659296849b8a4d21dbd11e8a4ae7910371318f3da4e9b64cc87b795ddf0b66bf4f2808eb7c43c36e46e5f9526e922a1fec65f96743df4017ac9343c7e9354da5b18994b917d793461323c5f297ba4eef1210a6836638d55250a4e507e56f709c68966dcd4846a4650e0361886bff7bf5d58aab4b8e2a43fda3948175b3247f112e56b2e30cd2d1105694fb380c",
    "a0ff900247f9b44d3aca72c3d477832e7c5372747c89025080cd677edea9bef02f9a05acd25ed11a741b3f6db568ac3d48e52db18aa9f08e15f89334514f916c7ffd9e184b66026adb91ccf3fde038a7463972f1245e59a81266334512a8fd4c20cb1a0795a7284fcc3df1bf0d2794ee32b0a9b0a341ccf1b10190432628c3e00a6ab6c04b292d84cd24f7d07573c7768cf54dea97111bae3e2a4bc4b6b0024ef2b770e000a1601f4518e3021e4779f9dde1958a7c2a44ccd0e90e0e1ad60079a56cd7e4dcf9fd4aa82f709c86abd31eff9cc34cb9c87048a249d80a97c6f8af9ef612cdbc58f5f070fa7a950b4fe06d7110db0e6e4ab4ae31a09979b3b7f77fad392308310238e288f83b3c1e7500d80c664c83bcedeade285fc9acaf877371724cf5622c3553f6c1b4625fe8f0330997404836bec5ed8167e3e73bfebd0e3db648338452f78a9e8b2e205b79ee882c7bbe8f5786dd28d1fdc99cb9cb438bdd32a1fd4936046e4e3691c70bf12ada7164e9664861138b6a47e4cda9d244bf6e878be6faad799e8a791576a8ab38aff69cba2496e70abd0281393f8ad7d7e0271cdd411bf505493452fa7903611ebcdf70f9302735c079030085bd39bf2301e730868f184f8fc6aa199005a7206ab4d4fe2b57ae54dca8abc28d67943a8d4b2dd6c35598c81c0b9264dd3248c64255930b22c87761fd34e9fbab8b6c3538ec68d87e16170e9a4c9b15692d8da90d9fc3e197c514b6c3c9ac2ccee5e7ce9acc581b3dcc18976d1d60ff6f6ed07ab0a1c8d8d7984506672b3ddf08c5cbd8186fd00d2f0f182db21592344189738c55ad0db153404b9d244f3da7057e976d3a5d3e6421d451c6870aa5d269554762e68e38df3d6730c33805409a8088d904d8bbb28a94805eba8e2909265a72a256b37405fda1f1cac67af90bf35e60b46bf11b80d9ed2cb6e3b0112c998854f698811b111c057790ae8caab794da68d5d06a8cb02d5f6a1af8dcbc932c0539468d5e7d86ee",
))


def solve(data):
    vals = data.split()
    if not vals:
        return b""
    n = int(vals[0])
    xs = [int(v) for v in vals[1:1 + n]]

    index = {}
    uniq = []
    order = []
    for x in xs:
        j = index.get(x)
        if j is None:
            j = len(uniq)
            index[x] = j
            uniq.append(x)
        order.append(j)

    factors = [dict() for _ in uniq]
    todo = []       # (idx, m, exp_mult) awaiting classification
    pending = []    # hard composites awaiting capped Brent
    hard_p1 = []    # capped-Brent survivors awaiting grouped p-1
    hard_full = []  # p-1 survivors awaiting full Brent

    for idx, x in enumerate(uniq):
        m = x
        g = gcd(m, _PRIMORIAL)
        if g > 1:
            fac = factors[idx]
            for grp, prod in _CHUNKS:
                if gcd(g, prod) > 1:
                    for p in grp:
                        if m % p == 0:
                            e = 0
                            while m % p == 0:
                                m //= p
                                e += 1
                            fac[p] = e
                            if m == 1:
                                break
                if m == 1:
                    break
        if m > 1:
            todo.append((idx, m, 1))

    while todo or pending or hard_p1 or hard_full:
        if todo:
            stack = todo
            todo = []
            while stack:
                idx, m, e = stack.pop()
                if m == 1:
                    continue
                if m < 1000000:
                    fac = factors[idx]
                    fac[m] = fac.get(m, 0) + e
                    continue
                r = isqrt(m)
                if r * r == m:
                    stack.append((idx, r, 2 * e))
                elif is_prime(m):
                    fac = factors[idx]
                    fac[m] = fac.get(m, 0) + e
                else:
                    pending.append((idx, m, e))
            continue
        if pending:
            batch_items = pending
            pending = []
            for idx, m, e in batch_items:
                f = fermat(m) or brent(m, _CAP_R, 1)
                if f:
                    todo.append((idx, f, e))
                    todo.append((idx, m // f, e))
                else:
                    hard_p1.append((idx, m, e))
            continue
        if hard_p1:
            items = hard_p1
            hard_p1 = []
            for s in range(0, len(items), _GROUP):
                active = items[s:s + _GROUP]
                mod = 1
                for _, m, _e in active:
                    mod *= m
                a = 2
                for exp in _P1_EXPS:
                    if not active:
                        break
                    a = pow(a, exp, mod)
                    nxt = []
                    changed = False
                    am1 = a - 1
                    for idx, m, e in active:
                        g = gcd(am1, m)
                        if g == 1:
                            nxt.append((idx, m, e))
                        elif g == m:
                            hard_full.append((idx, m, e))
                            changed = True
                        else:
                            todo.append((idx, g, e))
                            todo.append((idx, m // g, e))
                            changed = True
                    active = nxt
                    if changed and active:
                        mod = 1
                        for _, m, _e in active:
                            mod *= m
                        a %= mod
                hard_full.extend(active)
            continue
        # Full Brent with fresh constants until a proper factor appears.
        items = hard_full
        hard_full = []
        for idx, m, e in items:
            c = 2
            f = brent(m, 0, c)
            while not f:
                c += 1
                f = brent(m, 0, c)
            todo.append((idx, f, e))
            todo.append((idx, m // f, e))

    sigmas = []
    for fac in factors:
        sig = 1
        for p, e in fac.items():
            sig *= (pow(p, e + 1) - 1) // (p - 1)
        sigmas.append(sig)
    out = "\n".join(str(sigmas[j]) for j in order)
    return (out + "\n").encode() if out else b""


def main():
    try:
        names = [nm for nm in os.listdir("/input") if nm.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
