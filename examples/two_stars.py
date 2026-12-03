"""Exact endpoint-library cost for the two-star construction in the paper."""
from itertools import product

block_length = 3
words = list(product((0, 1), repeat=block_length))
zero = (0,) * block_length
scenarios = {(zero, word) for word in words} | {(word, zero) for word in words}
adaptive_endpoints = {("prefix", zero), ("suffix", zero)}
assert all(("prefix", prefix) in adaptive_endpoints or ("suffix", suffix) in adaptive_endpoints
           for prefix, suffix in scenarios)
assert (zero, words[-1]) in scenarios and (words[-1], zero) in scenarios
assert words[-1] != zero
common_slots = block_length * len(words)
adaptive_slots = block_length * len(adaptive_endpoints)
print(f"{len(scenarios)} scenarios: {common_slots} common and {adaptive_slots} adaptive slots; gap {common_slots/adaptive_slots:g}")
