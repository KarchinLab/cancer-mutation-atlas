"""OncoTree hierarchy helpers used by aggregate consumers."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class OncoTreeNode:
    code: str
    parent: str | None
    level: int


class OncoTree:
    """A validated, immutable view of an OncoTree tumor-types snapshot."""

    def __init__(self, nodes: list[OncoTreeNode]) -> None:
        by_code = {node.code: node for node in nodes}
        if len(by_code) != len(nodes):
            raise ValueError("OncoTree contains duplicate codes")
        if "TISSUE" not in by_code:
            by_code["TISSUE"] = OncoTreeNode("TISSUE", None, 0)
        for node in by_code.values():
            if node.parent is not None and node.parent not in by_code:
                raise ValueError(f"OncoTree node {node.code!r} has unknown parent {node.parent!r}")
        self._nodes = by_code

    @classmethod
    def from_path(cls, path: Path) -> OncoTree:
        with open(path) as handle:
            raw = json.load(handle)
        if not isinstance(raw, list):
            raise TypeError("OncoTree JSON must be a list of tumor type records")
        return cls([
            OncoTreeNode(
                code=str(item["code"]),
                parent=str(item["parent"]) if item.get("parent") else None,
                level=int(item["level"]),
            )
            for item in raw
        ])

    def codes_at_depth(self, depth: int) -> tuple[str, ...]:
        if depth < 0:
            raise ValueError("depth must be non-negative")
        return tuple(sorted(code for code, node in self._nodes.items() if node.level == depth))

    def ancestors(self, code: str) -> tuple[str, ...]:
        """Return a node and every ancestor, each once, for direct-count rollup."""
        result: list[str] = []
        while code:
            if code in result:
                raise ValueError(f"Cycle in OncoTree at {code!r}")
            if code not in self._nodes:
                raise ValueError(f"Unknown OncoTree code: {code}")
            result.append(code)
            code = self._nodes[code].parent or ""
        return tuple(result)

    def ancestor_at_depth(self, code: str, depth: int) -> str:
        """Return ``code``'s ancestor at depth, or itself if already shallower."""
        if depth < 0:
            return code
        try:
            node = self._nodes[code]
        except KeyError as exc:
            raise ValueError(f"Unknown OncoTree code: {code}") from exc
        seen: set[str] = set()
        while node.level > depth:
            if node.code in seen or node.parent is None:
                raise ValueError(f"Broken OncoTree parent chain at {node.code!r}")
            seen.add(node.code)
            node = self._nodes[node.parent]
        return node.code

    def is_descendant(self, code: str, ancestor: str) -> bool:
        """Return whether ``code`` is ``ancestor`` or one of its descendants."""
        if ancestor not in self._nodes:
            raise ValueError(f"Unknown OncoTree code: {ancestor}")
        if code not in self._nodes:
            raise ValueError(f"Unknown OncoTree code: {code}")
        current = self._nodes[code]
        seen: set[str] = set()
        while True:
            if current.code == ancestor:
                return True
            if current.parent is None:
                return False
            if current.code in seen:
                raise ValueError(f"Cycle in OncoTree at {current.code!r}")
            seen.add(current.code)
            current = self._nodes[current.parent]
