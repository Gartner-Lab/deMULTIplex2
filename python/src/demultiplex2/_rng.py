"""The default R >= 3.6 random stream used by deMULTIplex2.

NumPy supplies the MT19937 engine. Seeding, conversion to uniforms and
unweighted sampling follow R's defaults. Each instance owns its stream.
"""

from __future__ import annotations

import math
import operator

import numpy as np

_KIND = 10403  # Mersenne-Twister, Inversion, Rejection
_STATE_WORDS = 624
_INT_MAX = 2**31 - 1
_ZERO_FIXUP = float.fromhex("0x1.00000000fffffp-33")


def _integer(value: int, name: str) -> int:
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer")
    try:
        return operator.index(value)
    except TypeError:
        raise TypeError(f"{name} must be an integer") from None


class RRNG:
    """R-compatible uniforms and zero-based sample.int indices."""

    def __init__(self, seed: int):
        seed = _integer(seed, "seed")
        if not -_INT_MAX <= seed <= _INT_MAX:
            raise ValueError("seed must be an R integer from -2147483647 to 2147483647")
        # R advances a 32-bit congruential sequence 50 times, then reserves
        # its next word for the MT position before filling the 624-word key.
        key = np.empty(_STATE_WORDS, dtype=np.uint32)
        for _ in range(51):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
        for i in range(_STATE_WORDS):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
            key[i] = seed
        self._mt = np.random.MT19937(0)
        self._load_key(key, _STATE_WORDS)

    def _load_key(self, key: np.ndarray, pos: int) -> None:
        self._mt.state = {
            "bit_generator": "MT19937",
            "state": {"key": key, "pos": pos},
        }

    def get_state(self) -> np.ndarray:
        """Return an independent signed-integer copy in R .Random.seed format."""
        state = self._mt.state["state"]
        result = np.empty(_STATE_WORDS + 2, dtype=np.int32)
        result[:2] = (_KIND, state["pos"])
        result[2:] = state["key"].view(np.int32)
        return result

    def set_state(self, state) -> None:
        """Restore a stream saved by get_state() or R's default RNG."""
        state = np.asarray(state)
        if state.shape != (_STATE_WORDS + 2,) or state.dtype.kind not in "iu":
            raise ValueError("state must be a vector of 626 integers")
        if state[0] != _KIND or not 1 <= int(state[1]) <= _STATE_WORDS:
            raise ValueError("invalid R RNG kind or MT19937 position")
        if int(state.min()) < -(2**31) or int(state.max()) > _INT_MAX or not state[2:].any():
            raise ValueError("invalid R MT19937 state words")
        words = state[2:].astype(np.int32).view(np.uint32)
        self._load_key(words, int(state[1]))

    def uniform(self, n: int) -> np.ndarray:
        """Draw n R runif(0, 1) values, consuming one MT word per value."""
        n = _integer(n, "n")
        if n < 0:
            raise ValueError("n must be nonnegative")
        values = self._mt.random_raw(n).astype(np.float64)
        values *= 2.0**-32
        # R nudges a raw zero into the open interval without another draw.
        values[values == 0.0] = _ZERO_FIXUP
        return values

    def sample_indices(self, n: int, size: int) -> np.ndarray:
        """Match sample.int(n, size, replace=FALSE) - 1 for R's default sampler.

        Batches end before the number of required bits could change. Rejected
        indices consume words, but a batch never draws past the last accepted
        index. This preserves the stream for residuals and the next tag.
        """
        n = _integer(n, "n")
        size = _integer(size, "size")
        if not 0 <= size <= n <= 4_500_000_000_000_000:
            raise ValueError("expected 0 <= size <= n within R's sample.int limits")

        output = np.empty(size, dtype=np.int64)
        # sample.int uses a hash set for small samples of very large populations.
        use_hash = n > 10_000_000 and 2 * size <= n
        seen = set()
        # Store only changed slots in the shrinking population.
        swaps = {}
        remaining = n
        filled = 0
        while filled < size:
            bits = math.ceil(math.log2(remaining))
            batch = min(size - filled, 65_536)
            if not use_hash and bits:
                batch = min(batch, remaining - (1 << (bits - 1)))

            # R uses the high sixteen bits of each uniform, including an
            # extra word at exact multiples of 16 bits.
            width = bits // 16 + 1
            chunks = self._mt.random_raw(batch * width).reshape(batch, width) >> 16
            draws = chunks[:, 0]
            for j in range(1, width):
                draws = (draws << 16) | chunks[:, j]
            for slot in (draws & ((1 << bits) - 1)).tolist():
                if slot >= remaining:
                    continue
                if use_hash:
                    if slot in seen:
                        continue
                    seen.add(slot)
                    output[filled] = slot
                else:
                    remaining -= 1
                    output[filled] = swaps.get(slot, slot)
                    swaps[slot] = swaps.get(remaining, remaining)
                filled += 1
        return output
