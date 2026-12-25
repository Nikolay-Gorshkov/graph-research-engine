"""Shared paths and formats for the additive Graph QA extension."""

from pathlib import Path
from hashlib import sha256
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CI = HERE.parent
sys.path.insert(0, str(CI))
from quality import formula


def read(p):
    return Path(p).read_text(encoding="utf-8")


def load(p):
    return json.loads(read(p))


def dump(obj):
    return json.dumps(
        obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False
    )


def fingerprint(obj):
    return sha256(dump(obj).encode()).hexdigest()


def hash_file(p):
    with Path(p).open("rb") as f:
        return __import__("hashlib").file_digest(f, "sha256").hexdigest()


def save(path, content):
    with path.open("x", encoding="utf-8") as f:
        f.write(content if isinstance(content, str) else dump(content))


def issue(code, where, reason, evidence, fix, severity="critical"):
    return dict(
        code=code,
        location=str(where),
        reason=reason,
        evidence=str(evidence),
        fix=fix,
        severity=severity,
    )


CFG = load(HERE / "policy.json")
PROGRAM = ROOT / CFG["program"]
ARCHIVE = ROOT / CFG["archive"]
BLOCK = ROOT / CFG["block_records"]


def calc(name, **kw):
    return formula(CFG["formulas"][name], **kw)
