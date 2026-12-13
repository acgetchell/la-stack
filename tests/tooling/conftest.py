"""Keep temporary Git histories independent of the invoking checkout."""

from typing import TYPE_CHECKING

import pytest

from tests.tooling.support_checkout import isolate_git_environment

if TYPE_CHECKING:
    from collections.abc import Iterator


@pytest.fixture(scope="session", autouse=True)
def _isolated_git() -> Iterator[None]:
    """Apply isolation before module and function fixtures in every worker."""
    with pytest.MonkeyPatch.context() as environment:
        isolate_git_environment(environment)
        yield
