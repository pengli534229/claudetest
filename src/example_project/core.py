"""Core functions for the example project."""

from collections import Counter


def greet(name: str = "world") -> str:
    """Return a friendly greeting."""
    name = name.strip() or "world"
    return f"Hello, {name}!"


def word_count(text: str) -> dict[str, int]:
    """Count case-insensitive word occurrences in text."""
    words = (w.strip(".,!?;:\"'()").lower() for w in text.split())
    return dict(Counter(w for w in words if w))
