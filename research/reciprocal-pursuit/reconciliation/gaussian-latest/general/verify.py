"""Replay the family identities, exact census examples, and recognition checks."""

import json

from verify_examples import verify as verify_examples
from verify_family import verify as verify_family


if __name__ == "__main__":
    print(json.dumps({
        "family": verify_family(),
        "examples": verify_examples(),
    }, indent=2))
