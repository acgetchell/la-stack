"""Inspect GitHub Actions workflows and the Just validation recipes they invoke."""

from typing import TYPE_CHECKING, Any

import yaml

if TYPE_CHECKING:
    from pathlib import Path


def read_workflow(path: Path) -> dict[object, Any]:
    """Load a workflow mapping while preserving YAML key and job-setting types."""
    loader = yaml.SafeLoader(path.read_bytes())
    try:
        # PyYAML also assigns its boolean tag to on, off, yes and no.
        loader.yaml_implicit_resolvers = {
            first: [(tag, pattern) for tag, pattern in resolvers if tag != "tag:yaml.org,2002:bool" or first in {"t", "T", "f", "F"}]
            for first, resolvers in loader.yaml_implicit_resolvers.items()
        }
        workflow = loader.get_single_data()
    finally:
        loader.dispose()
    if not isinstance(workflow, dict):
        msg = f"Expected a workflow mapping in {path}"
        raise TypeError(msg)
    return workflow


def reachable_recipes(recipes: dict[str, dict[str, Any]], name: str) -> set[str]:
    """Collect the named Just recipe and its transitive prerequisites."""
    pending = [name]
    seen: set[str] = set()
    while pending:
        recipe = pending.pop()
        if recipe not in seen:
            seen.add(recipe)
            pending.extend(dependency["recipe"] for dependency in recipes[recipe]["dependencies"])
    return seen
