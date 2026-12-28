#!/usr/bin/env python3
"""Write the reference pages that follow from the code.

docs/parameters.md            from nextflow_schema.json
docs/development/versions.md  from the environment.yml and main.nf of the local modules

Only the Python standard library is used. A prek hook runs it, so the pages
always match the code.

Usage: python3 dev/docs/build_reference.py
"""

import json
import re
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def table(header: list[str], rows: list[list[str]]) -> str:
    """A Markdown table with padded columns, as prettier writes it."""
    widths = [max(3, *(len(row[i]) for row in [header, *rows])) for i in range(len(header))]
    line = lambda cells: "| " + " | ".join(cell.ljust(width) for cell, width in zip(cells, widths)) + " |"
    return "\n".join([line(header), "| " + " | ".join("-" * width for width in widths) + " |", *map(line, rows)])


def limits(spec: dict) -> str:
    """The accepted values of one parameter in words."""
    parts = []
    if "enum" in spec:
        parts.append("one of " + ", ".join(f"`{value}`" for value in spec["enum"]))
    if "minimum" in spec:
        parts.append(f"at least {spec['minimum']}")
    if "exclusiveMinimum" in spec:
        parts.append(f"above {spec['exclusiveMinimum']}")
    if "maximum" in spec:
        parts.append(f"at most {spec['maximum']}")
    if "exclusiveMaximum" in spec:
        parts.append(f"below {spec['exclusiveMaximum']}")
    return ", ".join(parts)


def parameters() -> str:
    schema = json.loads((REPO / "nextflow_schema.json").read_text(encoding="utf-8"))
    out = [
        "# bhagesh-h/methylarray: Parameters",
        "This page is written from [nextflow_schema.json](../nextflow_schema.json) by `dev/docs/build_reference.py`; do not edit it. "
        "[usage.md](usage.md) explains the main options in context. "
        "The same texts are printed by `nextflow run bhagesh-h/methylarray --help` and, for one parameter, by `--help <parameter>`.",
        "Parameters are given on the command line with two hyphens, or in a YAML or JSON file with `-params-file`. "
        "A parameter without a default is off or empty. Hidden parameters are for administrators and special cases.",
    ]
    for group in schema["$defs"].values():
        out += [f"## {group['title']}"]
        if group.get("description"):
            out.append(group["description"])
        for name, spec in group["properties"].items():
            kind = spec.get("type", "string")
            kind = " or ".join(kind) if isinstance(kind, list) else kind
            facts = [f"Type: {kind}"]
            if spec.get("format") in ("file-path", "directory-path", "path", "file-path-pattern"):
                facts[0] = f"Type: {spec['format'].replace('-', ' ')}"
            if limits(spec):
                facts.append(limits(spec))
            if "default" in spec and spec["default"] != "":
                default = spec["default"]
                facts.append(f"default `{str(default).lower() if isinstance(default, bool) else default}`")
            elif kind == "boolean":
                facts.append("default `false`")
            if name in group.get("required", []):
                facts.append("required")
            if spec.get("hidden"):
                facts.append("hidden")
            out += [f"### `--{name}`", spec.get("description", "")]
            if spec.get("help_text"):
                out.append(spec["help_text"].strip())
            out.append("; ".join(facts) + ".")
    return "\n\n".join(part for part in out if part) + "\n"


def versions() -> str:
    packages: dict[tuple[str, str], list[str]] = defaultdict(list)
    images: dict[str, list[str]] = defaultdict(list)
    for environment in sorted((REPO / "modules" / "local").glob("*/*/environment.yml")):
        module = environment.parent.relative_to(REPO / "modules" / "local").as_posix()
        for channel, package, version in re.findall(r"^\s*- ([\w-]+)::([^=\s]+)=([^=\s]+)", environment.read_text(encoding="utf-8"), re.M):
            packages[(package, version)].append(module)
        main = (environment.parent / "main.nf").read_text(encoding="utf-8")
        found = re.findall(r"'((?:community\.wave\.seqera\.io|docker\.io)/[^']+)'", main)
        found = found or re.findall(r'"((?:community\.wave\.seqera\.io|docker\.io)/[^"$]+)"', main)
        if found:
            images[found[-1]].append(module)
    config = (REPO / "nextflow.config").read_text(encoding="utf-8")
    nextflow = re.search(r"nextflowVersion\s*=\s*'[!>=]*([^']+)'", config).group(1)
    plugins = re.findall(r"id '([^'@]+)@([^']+)'", config)
    everywhere = len({module for modules in packages.values() for module in modules})
    listed = lambda modules: "every module" if len(modules) == everywhere else ", ".join(f"`{module}`" for module in modules)
    out = [
        "# Software versions",
        "This page is written from the local modules by `dev/docs/build_reference.py`; do not edit it. "
        "The versions of a finished run, with those of the packages that come as dependencies, are in `pipeline_info/methylarray_software_mqc_versions.yml` of its output folder.",
        "## Workflow",
        table(["Component", "Version"], [["Nextflow", f"{nextflow} or later"], *[[f"Plugin {name}", version] for name, version in plugins]]),
        "## Packages",
        "Every module pins the packages that its script loads. The packages are the same with containers and with conda.",
        table(["Package", "Version", "Modules"], [[package, version, listed(modules)] for (package, version), modules in sorted(packages.items())]),
        "## Images",
        "With Docker. Apptainer and Singularity use the matching image of the same registry, or convert the Docker image.",
        table(["Image", "Modules"], [[f"`{image}`", listed(modules)] for image, modules in sorted(images.items())]),
    ]
    return "\n\n".join(out) + "\n"


def main() -> None:
    for page, text in {"docs/parameters.md": parameters(), "docs/development/versions.md": versions()}.items():
        path = REPO / page
        if not path.exists() or path.read_text(encoding="utf-8") != text:
            path.write_text(text, encoding="utf-8")
            print(f"wrote {page}")


if __name__ == "__main__":
    main()
