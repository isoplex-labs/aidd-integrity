"""Common, JSON-serializable result for the Atlas preflight checks."""


def report(violations: list[str], prescription: str, **details) -> dict:
    return {
        "status": "BREACH" if violations else "SAFE",
        "passed": not violations,
        "violations": violations,
        "prescription": prescription,
        **details,
    }
