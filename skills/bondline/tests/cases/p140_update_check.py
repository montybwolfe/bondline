# 1.2.1: check_update(), the opt-in check for a newer release (off by default). The network is mocked: one GET of the
# public repo's tag list, the answer cached a day per machine, None and silence when offline or the reply is odd, and a
# notice that says how to update for each way of installing. enabled() reads BONDLINE_UPDATE_CHECK. Draws nothing.
import os, json, socket, tempfile, time, urllib.error, urllib.request
import bondline
from bondline import _update

os.environ["XDG_CACHE_HOME"] = tempfile.mkdtemp()
CACHE = _update._cache()
calls = []
REPLY = {"body": b""}

class Reply:
    def __init__(self, body): self.body = body
    def __enter__(self): return self
    def __exit__(self, *a): return False
    def read(self, n=-1): return self.body

def fake(req, timeout=None):
    calls.append((req.full_url, timeout))
    if isinstance(REPLY["body"], Exception): raise REPLY["body"]
    return Reply(REPLY["body"])
urllib.request.urlopen = fake

def refs(*tags):
    lines = ["001e# service=git-upload-pack", "0000" + "a" * 40 + " HEAD\0multi_ack", "a" * 40 + " refs/heads/main"]
    for t in tags: lines += ["b" * 40 + " refs/tags/v" + t, "c" * 40 + " refs/tags/v" + t + "^{}"]
    return "\n".join(lines).encode()

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def fresh(body):
    if os.path.exists(CACHE): os.remove(CACHE)
    REPLY["body"] = body; calls.clear()
    return bondline.check_update()

real = _update._installed()
ver, newer = "1.2.1", "1.2.2"
_update._installed = lambda: ver     # pinned, so this file's expected output doesn't change with each release
run("reads the installed version", lambda: real == bondline.__version__)
run("exported", lambda: bondline.check_update is _update.check_update)

for v in (None, "", "0", "off", "1", "true", "ON", " yes "):
    if v is None: os.environ.pop("BONDLINE_UPDATE_CHECK", None)
    else: os.environ["BONDLINE_UPDATE_CHECK"] = v
    run("enabled(%r)" % v, _update.enabled)
os.environ.pop("BONDLINE_UPDATE_CHECK", None)

print("-- a newer release")
n = fresh(refs("1.0.0", "1.1.0", ver, newer))
run("notice names the versions", lambda: (newer + " is available" in n, "(this is " + ver + ")" in n))
run("marketplace, zip and Claude Code steps", lambda: ("Customize > Plugins" in n, "bondline-%s.zip" % newer in n,
    "claude plugin update bondline@bondline" in n))
run("one request, to the repo's tag list, short timeout", lambda: (len(calls), calls[0][0].endswith(".git/info/refs?service=git-upload-pack"), calls[0][1]))
run("cache written", lambda: (json.load(open(CACHE))["latest"], json.load(open(CACHE))["current"] == ver))

print("-- cached for a day")
calls.clear(); REPLY["body"] = urllib.error.URLError("must not be asked")
run("second check is the same notice", lambda: bondline.check_update() == n)
run("and asks nothing", lambda: len(calls))
c = json.load(open(CACHE)); c["checked"] = time.time() - 2 * 86400; json.dump(c, open(CACHE, "w"))
REPLY["body"] = refs(ver)
run("a day later it asks again", lambda: (bondline.check_update(), len(calls)))
c = json.load(open(CACHE)); c["current"] = "0.9.0"; c["latest"] = newer; json.dump(c, open(CACHE, "w")); calls.clear()
run("a cache from another installed version is ignored", lambda: (bondline.check_update(), len(calls)))
open(CACHE, "w").write("{not json"); calls.clear()
run("a broken cache file is replaced", lambda: (bondline.check_update(), len(calls), json.load(open(CACHE))["latest"]))

print("-- nothing to say")
run("same version", lambda: fresh(refs("1.1.0", ver)))
run("only older tags", lambda: fresh(refs("1.0.0", "1.1.0")))
run("no tags", lambda: fresh(refs()))
run("offline", lambda: fresh(urllib.error.URLError("Name or service not known")))
run("timed out", lambda: fresh(socket.timeout("timed out")))
run("refused by a proxy", lambda: fresh(urllib.error.HTTPError(_update.REFS, 403, "Forbidden", {}, None)))
run("not a tag list", lambda: fresh(b"<html>sign in</html>"))
run("offline is cached too", lambda: (calls.clear(), bondline.check_update(), len(calls))[1:])

print("-- versions compare as numbers")
run("1.10.0 after 1.9.0", lambda: _update._v("1.10.0") > _update._v("1.9.0"))
run("newest of several", lambda: fresh(refs("1.9.0", "1.10.0", "1.2.0")).split(" is ")[0])

print("-- an unwritable cache folder")
os.environ["XDG_CACHE_HOME"] = "/proc/no-such-dir"
REPLY["body"] = refs(newer); calls.clear()
run("still answers", lambda: (bondline.check_update() == n, len(calls)))
