# discussion/r-translation/prepare_session.py
"""Stage the dedicated EC2 translation session. Never start Codex or run science."""

import os
from pathlib import Path
import tomllib

import tomli_w


SOURCE = Path(__file__).resolve().parent
SESSION = Path("/data2/bap1-r")
PROJECT = Path("/data2/codex/research/R")
HOME = Path("/home/ubuntu/bap1-r-codex")
PREVIOUS = Path("/home/ubuntu/astra-codex/config.toml")


def translation_settings():
    settings = tomllib.loads((SOURCE / "translation.toml").read_text())
    previous = tomllib.loads(PREVIOUS.read_text())
    # Keep the lab's plugin sources and Slack selection. Do not import hooks,
    # old profiles, other MCP servers, auth files, thread history or project trust.
    if "marketplaces" in previous:
        settings["marketplaces"] = previous["marketplaces"]
    slack = {
        key: value
        for key, value in previous.get("plugins", {}).items()
        if key.split("@")[0] == "slack"
    }
    if slack:
        settings["plugins"] = slack
    if "model_reasoning_effort" in previous:
        settings["model_reasoning_effort"] = previous["model_reasoning_effort"]

    profile = settings["permissions"][settings["default_permissions"]]
    writable = {path for path, mode in profile["filesystem"].items() if mode == "write"}
    if writable != {str(SESSION), str(PROJECT)} or settings["sqlite_home"] != str(HOME):
        raise ValueError("Unexpected translation paths in translation.toml")
    encoded = tomli_w.dumps(settings)
    if tomllib.loads(encoded) != settings:
        raise ValueError("Translation configuration did not survive TOML serialization")
    return encoded


def prepare_session():
    if os.environ.get("CODEX_HOME") != str(HOME):
        raise ValueError(f"Set CODEX_HOME={HOME} in the translation terminal")
    if SOURCE != PROJECT.parent / "discussion/r-translation":
        raise ValueError("Run from the synchronized EC2 research tree")
    for directory in (SESSION, PROJECT, HOME):
        if directory.resolve() != directory or directory.is_symlink():
            raise ValueError(f"Expected a direct directory path at {directory}")
    for example in (
        "05_coordinated_changes",
        "33_multi_mark_diffbind_integration",
        "96_escaper_histone_vs_rna",
        "102_k119ub_peak_methylation",
    ):
        path = SESSION / "examples" / f"section_{example}.R"
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing early-modality example: {path}")

    files = {SESSION / "AGENTS.md": (SOURCE / "AGENTS.source.md").read_bytes()}
    for name in ("GOAL.md", "STYLE.md", "PROCESS.md", "EQUIVALENCE.md"):
        files[SESSION / name] = (SOURCE / name).read_bytes()
    files[HOME / "config.toml"] = translation_settings().encode()

    # An interrupted installation can resume. An existing, changed file belongs to Zara.
    for path, content in files.items():
        if path.is_symlink() or (path.exists() and path.read_bytes() != content):
            raise FileExistsError(
                f"Different file already exists, left untouched: {path}"
            )
    for directory in (
        HOME,
        PROJECT,
        SESSION / "work/scratch",
        SESSION / "work/cache",
        SESSION / "work/environments",
    ):
        directory.mkdir(parents=True, exist_ok=True)
    for path, content in files.items():
        if not path.exists():
            with path.open("xb") as output:
                output.write(content)
        if path.read_bytes() != content:
            raise OSError(f"Incorrect staged content: {path}")
        print("Ready", path)
    print("R project", PROJECT)
    print("Session materials ready. Login and Remote Control are separate steps.")


if __name__ == "__main__":
    os.umask(0o077)
    prepare_session()
