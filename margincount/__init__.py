"""Exact counting of matrices with prescribed margins."""
from .core import (
    MarginCounter, brute_count, brute_graphs, count_graphs, count_matrices,
    count_unsorted_states, entry_distribution, erdos_gallai,
    finite_differences, gale_ryser, w_binary, w_cap, w_contingency,
    w_factorial, w_geometric, w_linear, w_signed, w_trivial,
)

__all__ = [
    "MarginCounter", "brute_count", "brute_graphs", "count_graphs",
    "count_matrices", "count_unsorted_states", "entry_distribution",
    "erdos_gallai", "finite_differences", "gale_ryser", "w_binary", "w_cap",
    "w_contingency", "w_factorial", "w_geometric", "w_linear", "w_signed",
    "w_trivial",
]
