"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Version 3: small factors below 1000 are stripped with one primorial
gcd and extracted from that gcd; perfect squares go through their
root; primality uses deterministic Miller-Rabin base sets proven for
the size of the number (the 7-base set below is deterministic for all
n < 2^64); remaining composites are split by Pollard-Brent with the
polynomial constant and start derived deterministically from n,
running up to four coprime composites in lockstep packed into one
big integer by the Chinese remainder theorem.
Sigma comes from the factorisation by the product formula, in exact
arbitrary precision. Duplicate inputs are cached.
"""

from math import gcd, isqrt
from os import environ, listdir, makedirs, path

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
    443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
    523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
    787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
    877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
    971, 977, 983, 991, 997,
)

# Product of the primes below 1000. gcd(n, PRIMORIAL) holds each
# distinct prime factor of n below 1000 exactly once, so one gcd
# replaces trial-dividing n by all 168 primes.
PRIMORIAL = (
    19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910
)

# Deterministic Miller-Rabin bases for n < 2^64.
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin; n has no prime factor below 1000.

    The smaller base sets are the proven ones for their ranges:
    [2, 7, 61] below 4,759,123,141; [2, 13, 23, 1662803] below
    1,122,004,669,633; the first five primes below 2,152,302,898,747;
    and the 7-base set above that, proven below 2^64. In particular
    strong pseudoprimes to the first eleven prime bases, which occur
    below 2^62, are still judged composite.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1122004669633:
        bases = (2, 13, 23, 1662803)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def pollard_brent(n, shift=0):
    """Return a nontrivial factor of composite n.

    Brent's cycle search with the gcd batched every 256 steps. The
    constant and start come from a fixed mixing of n, so the walk is
    deterministic across runs but is not the x^2 + 1 from 2 walk that
    some inputs are crafted to defeat; on failure (gcd collapses to
    n even after backtracking, or the block size cap is hit) the next
    constant and start are tried.
    """
    z = n ^ (n >> 33)
    z = z * 0xFF51AFD7ED558CCD & 0xFFFFFFFFFFFFFFFF
    z ^= z >> 33
    c = 1 + (z + shift) % (n - 3)
    y = 2 + ((z >> 21) + shift) % (n - 3)
    while True:
        g = 1
        r = 1
        q = 1
        x = ys = y
        while g == 1 and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                step = r - k
                if step > 256:
                    step = 256
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 256
            r <<= 1
        if g == n:
            # Backtrack through the last batch one step at a time.
            g = 1
            for _ in range(512):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g != 1:
                    break
        if 1 < g < n:
            return g
        c += 1
        if c >= n - 2:
            c = 1
        y += 1
        if y >= n - 1:
            y = 2



def pollard_packed(ns):
    """Pollard-Brent on several pairwise coprime composites at once.

    The walks are packed into one integer by the Chinese remainder
    theorem: the packed value Y satisfies Y = y_i (mod n_i) for each
    walk, and likewise for the block start X, the batch product Q,
    and the constants C, so one packed step
    Y = (Y*Y + C) % M, Q = Q*(X - Y) % M advances every walk, with
    M the product of the active moduli. gcd(Q, n_i) is the usual
    batched gcd for walk i. A walk that finds its factor is removed
    and the rest are repacked into the smaller modulus, so an easy
    composite does not slow the hard ones sharing its pack. Returns
    a list with a nontrivial factor per n, or None where the packed
    walk collapsed (gcd = n_i) or hit the block cap; the caller then
    falls back to the sequential walk with a shifted constant.
    """
    results = [None] * len(ns)
    active = list(range(len(ns)))
    consts = []
    starts = []
    for n in ns:
        z = n ^ (n >> 33)
        z = z * 0xFF51AFD7ED558CCD & 0xFFFFFFFFFFFFFFFF
        z ^= z >> 33
        consts.append(1 + z % (n - 3))
        starts.append(2 + (z >> 21) % (n - 3))

    def build(idxs, y_res, x_res, q_res):
        modulus = 1
        for i in idxs:
            modulus *= ns[i]
        coeffs = []
        for i in idxs:
            co = modulus // ns[i]
            coeffs.append(co * pow(co, -1, ns[i]))

        def pack(residues):
            total = 0
            for residue, coeff in zip(residues, coeffs):
                total += residue * coeff
            return total % modulus

        return (modulus, pack([consts[i] for i in idxs]), pack(y_res),
                pack(x_res), pack(q_res))

    modulus, const, y, x, q = build(active, starts, starts,
                                     [1] * len(ns))
    r = 1
    while active and r <= 1 << 22:
        x = y
        for _ in range(r):
            y = (y * y + const) % modulus
        k = 0
        while k < r and active:
            step = r - k
            if step > 256:
                step = 256
            for _ in range(step):
                y = (y * y + const) % modulus
                q = q * (x - y) % modulus
            finished = []
            for i in active:
                g = gcd(q, ns[i])
                if g != 1:
                    finished.append((i, g))
            if finished:
                for i, g in finished:
                    if g < ns[i]:
                        results[i] = g
                    active.remove(i)
                if active:
                    modulus, const, y, x, q = build(
                        active,
                        [y % ns[i] for i in active],
                        [x % ns[i] for i in active],
                        [q % ns[i] for i in active])
            k += 256
        r <<= 1
    return results


def sigma_all(values):
    """Sigma of each distinct value, factored with a shared worklist.

    Tasks are (index, n, mult, stripped): factor n into the dict of
    values[index] with exponents scaled by mult; stripped means n is
    already coprime to every prime below 1000. Composites that reach
    Pollard-Brent are collected per round and split in packs of up
    to four pairwise coprime moduli (see pollard_packed); their
    subfactors rejoin the worklist.
    """
    factors = [{} for _ in values]
    tasks = [(i, x, 1, False) for i, x in enumerate(values)]
    while tasks:
        pollard_items = []
        while tasks:
            i, n, mult, stripped = tasks.pop()
            out = factors[i]
            if not stripped:
                g = gcd(n, PRIMORIAL)
                if g > 1:
                    # Distinct small prime factors of n, read off g.
                    # The scan stops once p * p exceeds what is left
                    # of g; any remainder of g is then prime.
                    small = []
                    for p in PRIMES:
                        if p * p > g:
                            break
                        if g % p == 0:
                            small.append(p)
                            g //= p
                    if g > 1:
                        small.append(g)
                    for p in small:
                        if p == 2:
                            e = (n & -n).bit_length() - 1
                            n >>= e
                        else:
                            e = 0
                            while n % p == 0:
                                n //= p
                                e += 1
                        out[p] = out.get(p, 0) + e * mult
                        if n == 1:
                            break
                    if n == 1:
                        continue
            # No prime factor below 1000 remains, so below 1009^2
            # the cofactor is prime.
            if n < 1018081:
                out[n] = out.get(n, 0) + mult
                continue
            root = isqrt(n)
            if root * root == n:
                tasks.append((i, root, mult * 2, True))
                continue
            if is_prime(n):
                out[n] = out.get(n, 0) + mult
                continue
            pollard_items.append((i, n, mult))
        if not pollard_items:
            break
        packs = []
        for item in pollard_items:
            for pack in packs:
                if len(pack) < 4 and all(
                        gcd(item[1], other[1]) == 1 for other in pack):
                    pack.append(item)
                    break
            else:
                packs.append([item])
        for pack in packs:
            if len(pack) == 1:
                divisors = [pollard_brent(pack[0][1])]
            else:
                try:
                    divisors = pollard_packed([item[1] for item in pack])
                except Exception:
                    # The packed walk is an optimisation only; the
                    # sequential walk below is the correctness path.
                    divisors = [None] * len(pack)
            for (i, n, mult), d in zip(pack, divisors):
                if d is None:
                    d = pollard_brent(n, shift=1)
                tasks.append((i, d, mult, True))
                tasks.append((i, n // d, mult, True))
    sigmas = []
    for out in factors:
        result = 1
        for p, e in out.items():
            result *= (pow(p, e + 1) - 1) // (p - 1)
        sigmas.append(result)
    return sigmas


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [name for name in listdir(in_dir) if name.endswith(".in")]
    names.sort()
    in_name = names[0]
    with open(path.join(in_dir, in_name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    values = []
    index = {}
    order = []
    for token in data[1:1 + count]:
        x = int(token)
        slot = index.get(x)
        if slot is None:
            slot = len(values)
            index[x] = slot
            values.append(x)
        order.append(slot)
    sigmas = sigma_all(values)
    lines = [str(sigmas[slot]) for slot in order]
    makedirs(out_dir, exist_ok=True)
    out_name = in_name[:-3] + ".out"
    with open(path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
