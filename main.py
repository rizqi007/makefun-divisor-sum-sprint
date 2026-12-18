import os
import sys
from math import gcd, isqrt
from random import Random

# Small primes up to 1000, generated once at startup (cheap sieve).
def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, is_p in enumerate(sieve) if is_p]

_SMALL = _small_primes()

# Deterministic Miller-Rabin bases for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_sigma_cache = {}


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
        if p > 50:
            break
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n, rng):
    """Return a nontrivial factor of composite n (Brent's rho, batched gcd)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff:
                        q = (q * diff) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
            if g == n:
                continue  # unlucky parameters; retry with fresh ones
        return g


def _factor_into(n, rng, out):
    """Append prime factors (with multiplicity) of n to list out."""
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        root = isqrt(v)
        if root * root == v:
            # Perfect square (covers large prime squares instantly,
            # where rho would otherwise have to hunt for the root).
            stack.append(root)
            stack.append(root)
            continue
        if is_prime(v):
            out.append(v)
            continue
        d = _pollard_brent(v, rng)
        stack.append(d)
        stack.append(v // d)


def sigma(x):
    """Exact sum of all positive divisors of x."""
    cached = _sigma_cache.get(x)
    if cached is not None:
        return cached
    n = x
    result = 1
    # Trial division by small primes: strips smooth part quickly and
    # handles prime powers of small primes directly.
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            term = 1
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                term += power
            result *= term
            if n == 1:
                break
    if n > 1:
        if is_prime(n):
            result *= n + 1
        else:
            factors = []
            # Deterministic seed derived from n: reproducible behaviour,
            # no dependence on global RNG state.
            rng = Random(n ^ 0x9E3779B97F4A7C15)
            _factor_into(n, rng, factors)
            factors.sort()
            i = 0
            nf = len(factors)
            while i < nf:
                p = factors[i]
                term = 1
                power = 1
                while i < nf and factors[i] == p:
                    power *= p
                    term += power
                    i += 1
                result *= term
    _sigma_cache[x] = result
    return result


def solve_bytes(data):
    vals = list(map(int, data.split()))
    if not vals:
        return ""
    count = vals[0]
    xs = vals[1:1 + count]
    if len(xs) < count:
        # Malformed/short input: fall back to treating every value as an X
        # only if that interpretation is unambiguous.
        xs = vals[1:] if len(vals) > 1 else vals
    return "\n".join(str(sigma(x)) for x in xs) + ("\n" if xs else "")


def main():
    in_dir = "/input"
    names = []
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in sorted(names):
            with open(os.path.join(in_dir, name), "rb") as fh:
                answer = solve_bytes(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(answer)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_bytes(data))


if __name__ == "__main__":
    main()
