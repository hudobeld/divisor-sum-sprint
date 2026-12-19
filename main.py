import os
from math import gcd, isqrt

# Small primes for trial division (sieve to 1000 at import; cheap).
def _sieve(limit=1000):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if bs[i]]

SMALL = _sieve()
# Product of small primes for one batch gcd per number.
PROD = 1
for _p in SMALL:
    PROD *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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

def pollard(n):
    """Brent's Pollard rho; returns a nontrivial factor of composite n.

    The batch product q is reduced mod n only every 32 steps: the
    unreduced product stays under ~2000 bits, so big-int multiplies
    in C replace a Python-level mod on every step.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 256
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                done = 0
                while done < lim:
                    b = 32 if lim - done > 32 else lim - done
                    for _ in range(b):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    done += b
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial cycled mod both factors; try another

def factor(n, out):
    if n == 1:
        return
    # Perfect squares (prime powers p^2, p near 2^31) split instantly
    # instead of costing a full rho run.
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)

def sigma(x):
    fac = {}
    n = x
    # Batch-strip small prime factors with one gcd.
    g = gcd(n, PROD)
    if g > 1:
        for p in SMALL:
            if p * p > n:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                if n == 1:
                    break
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        # (p^(e+1)-1)/(p-1), exact
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    data = None
    out_path = None
    if os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        if names:
            name = names[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            os.makedirs(out_dir, exist_ok=True)
            out_path = os.path.join(out_dir, name[:-3] + ".out")
    if data is None:
        import sys
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    vals = nums[1:1 + count]
    text = "\n".join(str(sigma(v)) for v in vals) + "\n"
    if out_path:
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
