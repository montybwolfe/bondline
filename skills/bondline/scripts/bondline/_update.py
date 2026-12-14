"""Opt-in check for a newer bondline release (off by default; SKILL.md section 1 says when Claude runs it).

check_update() asks the public repository for its release tags (one GET, the request `git clone` starts with, so it
works wherever cloning from github.com does), compares the newest vX.Y.Z with the installed version and returns a short
notice saying how to update, or None. The answer is cached for a day in ~/.cache/bondline/update-check.json, so GitHub
is asked at most once a day per machine. Offline, slow or refused: None, silently. Nothing here touches drawing, so
renders stay deterministic. Standard library only: SKILL.md's setup runs this file on its own, without the engine.
"""
import json, os, re, sys, time, urllib.request

REPO = "https://github.com/montybwolfe/bondline"
REFS = REPO + ".git/info/refs?service=git-upload-pack"
DAY = 86400
ON = ("1", "true", "yes", "on")


def _v(s):
    return tuple(int(x) for x in re.findall(r"\d+", s)[:3])


def _installed():
    return re.search(r'__version__ = "([^"]+)"', open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "__init__.py")).read()).group(1)


def _cache():
    return os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache"), "bondline", "update-check.json")


def _latest(timeout):
    with urllib.request.urlopen(urllib.request.Request(REFS, headers={"User-Agent": "bondline"}), timeout=timeout) as r:
        tags = re.findall(r"refs/tags/v(\d+\.\d+\.\d+)", r.read(1 << 20).decode("ascii", "replace"))
    return max(tags, key=_v) if tags else None


def notice(latest, current):
    """The message for the user: what is out and how to update for each way of installing bondline."""
    return (f"bondline {latest} is available (this is {current}). To update: "
            "on claude.ai or in the Claude app with the bondline marketplace added, open the Plugins page (Customize > "
            "Plugins) and update, or sync, the bondline marketplace; "
            f"if you uploaded the zip, download bondline-{latest}.zip from {REPO}/releases/latest and upload it again; "
            "in Claude Code, run `claude plugin marketplace update bondline` and then "
            "`claude plugin update bondline@bondline`, then /reload-plugins.")


def check_update(timeout=3.0):
    """Return (and print) an update notice if a newer bondline release exists, else None. Never raises."""
    try:
        current, path, now = _installed(), _cache(), time.time()
        try:
            with open(path) as f: c = json.load(f)
            fresh = c.get("current") == current and 0 <= now - c["checked"] < DAY
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            fresh = False
        if fresh:
            latest = c.get("latest")
        else:
            try:
                latest = _latest(timeout)
            except Exception:      # offline, blocked by a proxy, timed out, an odd reply: say nothing, ask again tomorrow
                latest = None
            try:
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(path, "w") as f: json.dump({"checked": now, "current": current, "latest": latest}, f)
            except OSError:
                pass
        if not isinstance(latest, str) or _v(latest) <= _v(current):
            return None
        msg = notice(latest, current)
        print(msg)
        return msg
    except Exception:
        return None


def enabled():
    """True when the user has switched the check on with BONDLINE_UPDATE_CHECK=1 (or true/yes/on)."""
    return os.environ.get("BONDLINE_UPDATE_CHECK", "").strip().lower() in ON

