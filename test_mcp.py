import json, urllib.request, base64, struct, sys, os

URL = os.environ.get("MCP_URL", "http://127.0.0.1:8791/mcp")

def rpc(method, params=None, id=1):
    body = json.dumps({"jsonrpc": "2.0", "id": id, "method": method, "params": params or {}}).encode()
    req = urllib.request.Request(URL, data=body, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read())

def call(name, args, id=1):
    r = rpc("tools/call", {"name": name, "arguments": args}, id)
    res = r.get("result", {})
    if res.get("isError"):
        return None, res["content"][0]["text"]
    return json.loads(res["content"][0]["text"]), None

def ok(label, cond, detail=""):
    print(f"{'PASS' if cond else 'FAIL'}  {label}  {detail}")
    return cond

fails = 0
def check(label, cond, detail=""):
    global fails
    if not ok(label, cond, detail):
        fails += 1

# 1. box volume/area
d, e = call("make_primitive", {"shape": "box", "x": 10, "y": 10, "z": 10}, 1)
check("box 10^3 volume == 1000", abs(d["volume"] - 1000) < 1e-6, f"{d['volume']}")
check("box 10^3 area == 600", abs(d["area"] - 600) < 1e-6, f"{d['area']}")
check("box 12 triangles", d["triangles"] == 12, str(d["triangles"]))

# 2. STL is valid binary STL: 80-byte header + u32 count + 50 bytes/tri
raw = base64.b64decode(d["stl_base64"])
n = struct.unpack("<I", raw[80:84])[0]
check("STL triangle count matches", n == d["triangles"], f"header={n} field={d['triangles']}")
check("STL length correct", len(raw) == 84 + 50 * n, f"{len(raw)} vs {84+50*n}")

# 3. sphere volume 4/3 pi r^3
import math
d, e = call("measure", {"solid": {"shape": "sphere", "radius": 5}}, 2)
exp = 4/3 * math.pi * 125
check("sphere r=5 volume", abs(d["volume"] - exp) / exp < 0.02, f"{d['volume']:.4f} vs {exp:.4f} (mesh approx)")

# 4. boolean difference 1000-64
d, e = call("boolean", {"a": {"shape": "box", "x": 10, "y": 10, "z": 10},
                        "b": {"shape": "box", "x": 4, "y": 4, "z": 4},
                        "op": "difference"}, 3)
if e:
    check("boolean difference", False, f"error: {e}")
else:
    check("difference volume ~936", abs(d["volume"] - 936) < 1.0, f"{d['volume']:.3f}")

# 5. boolean union
d, e = call("boolean", {"a": {"shape": "box", "x": 2, "y": 2, "z": 2},
                        "b": {"shape": "box", "x": 2, "y": 2, "z": 2},
                        "op": "union"}, 4)
if e:
    check("boolean union", False, f"error: {e}")
else:
    check("union of coincident cubes == 8 (no double count)",
          abs(d["volume"] - 8) < 1e-3, f"{d['volume']:.4f}")

# 6. errors
_, e = call("measure", {"solid": {"shape": "box", "x": -1, "y": 1, "z": 1}}, 5)
check("negative dimension rejected", e is not None and "positive" in e, str(e))
_, e = call("measure", {"solid": {"shape": "box", "x": 1e12, "y": 1, "z": 1}}, 6)
check("oversized dimension rejected", e is not None and "cap" in e, str(e))
_, e = call("measure", {"solid": {"shape": "blob", "x": 1}}, 7)
check("unknown shape rejected", e is not None and "unknown shape" in e, str(e))
_, e = call("nope", {}, 8)
check("unknown tool rejected", e is not None and "unknown tool" in e, str(e))
_, e = call("measure", {"solid": {"shape": "box", "x": "abc", "y": 1, "z": 1}}, 9)
check("non-numeric rejected", e is not None, str(e))

print()
print("FAILURES:", fails)
sys.exit(1 if fails else 0)
