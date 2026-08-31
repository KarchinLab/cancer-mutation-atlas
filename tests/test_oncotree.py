from __future__ import annotations

from cancer_mutation_atlas.oncotree import OncoTree, OncoTreeNode


def test_synthesizes_root_and_resolves_ancestors() -> None:
    tree = OncoTree([
        OncoTreeNode("BREAST", "TISSUE", 1),
        OncoTreeNode("BRCA", "BREAST", 2),
        OncoTreeNode("IDC", "BRCA", 3),
    ])
    assert tree.codes_at_depth(0) == ("TISSUE",)
    assert tree.ancestor_at_depth("IDC", 1) == "BREAST"
    assert tree.ancestor_at_depth("IDC", 0) == "TISSUE"
    assert tree.ancestor_at_depth("BRCA", 3) == "BRCA"
    assert tree.ancestor_at_depth("IDC", -1) == "IDC"
    assert tree.is_descendant("IDC", "BREAST")
    assert not tree.is_descendant("BREAST", "IDC")
