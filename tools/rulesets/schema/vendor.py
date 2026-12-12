#!/usr/bin/env python3
"""Write request.json, the schema tools/test-rulesets.sh validates the rulesets against,
from GitHub's OpenAPI description of its REST API.

Usage: tools/rulesets/schema/vendor.py <api.github.com.json> <commit>
<api.github.com.json> is descriptions/api.github.com/api.github.com.json of
github/rest-api-description at <commit>. The fragment is the request body of
POST /repos/{owner}/{repo}/rulesets with every $ref inlined, the rule types limited to
RULE_TYPES, descriptions and examples dropped, OpenAPI's `nullable` written as a JSON
Schema type, and every object closed to properties it does not name.
"""

import json
import os
import sys

RULE_TYPES = [
    "creation",
    "update",
    "deletion",
    "non_fast_forward",
    "pull_request",
    "required_status_checks",
    "file_extension_restriction",
    "max_file_size",
]
DROP = {"description", "example", "examples", "title", "default", "deprecated"}


def main(api_path, commit):
    with open(api_path, encoding="utf-8") as f:
        api = json.load(f)

    def resolve(node):
        if isinstance(node, list):
            return [resolve(x) for x in node]
        if not isinstance(node, dict):
            return node
        if "$ref" in node:
            target = api
            for key in node["$ref"][2:].split("/"):
                target = target[key]
            return resolve(target)
        out = {k: resolve(v) for k, v in node.items() if k not in DROP}
        if out.pop("nullable", False):
            out["type"] = [out["type"], "null"]
        if "properties" in out:
            out["additionalProperties"] = False
        return out

    operation = api["paths"]["/repos/{owner}/{repo}/rulesets"]["post"]
    schema = resolve(operation["requestBody"]["content"]["application/json"]["schema"])
    rules = schema["properties"]["rules"]["items"]
    kept = [r for r in rules["oneOf"] if r["properties"]["type"]["enum"][0] in RULE_TYPES]
    if len(kept) != len(RULE_TYPES):
        sys.exit("vendor.py: a rule type of RULE_TYPES is missing upstream")
    rules["oneOf"] = kept
    out = {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$comment": "Written by vendor.py from the upstream commit x-upstream names.",
        "x-upstream": "github/rest-api-description@" + commit,
    }
    out.update(schema)
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "request.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
        f.write("\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__.split("\n\n")[1])
    main(sys.argv[1], sys.argv[2])
