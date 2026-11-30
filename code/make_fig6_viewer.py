#!/usr/bin/env python3
"""Figure 6 as an interactive WebGL page: the four interfaces of data/figure6_manual/ with their interface waters.

Writes outputs/figures/fig6_viewer.html, one self-contained file that opens from disk in Google Chrome. It uses
plain WebGL written here (no libraries, no network). Per panel it shows the C-alpha backbone tubes of the two
components (blue front, green back), the white-grey surface of the back component carved to the region near the
front component, and the interface waters as red spheres, with the colours and initial views of
data/figure6_viewer/panels.json. Waters of 1cho, 1dvf and 1got are read from this run's
outputs/results/water_interface_waters.csv; those of 1jtg (substitute for the paper's *3, viewer only, in no table
or statistic) are computed here with the same function. The page is a new rendering from the data; it does not
reproduce the hand-made PNGs pixel for pixel.

Usage:
    python code/make_fig6_viewer.py [--only 1cho 1jtg] [--out PATH]
Needs outputs/results/water_interface_waters.csv (python code/interface_waters.py).
"""
import argparse
import base64
import json
import sys
from pathlib import Path

import numpy as np

import fig6_mesh as fm
from paths import FIGS, RESULTS, rel

DEFAULT_OUT = FIGS / "fig6_viewer.html"


def pack(mesh, colour):
    """Triangle mesh as base64 float32 positions and normals plus base64 uint32 indices."""
    v, n, t = mesh

    def b64(a, dtype):
        return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode("ascii")
    return {"color": colour, "position": b64(v, "<f4"), "normal": b64(n, "<f4"), "index": b64(t, "<u4")}


def build_panel(panel, cfg):
    data = fm.load_panel(panel)
    col = cfg["colors"]
    objects = []
    for key, label in (("back", "Back component backbone"), ("front", "Front component backbone")):
        mesh = fm.merge([fm.tube_mesh(t, cfg["tube_radius"]) for t in fm.ca_traces(data[key])])
        objects.append(dict(pack(mesh, col[key]), name=label, group=key))
    surf = fm.surface_mesh(data["back"], data["front"], panel["surface_carve_cutoff"])
    objects.append(dict(pack(surf, col["surface"]), name="Interface surface (back component)", group="surface"))
    objects.append(dict(pack(fm.sphere_mesh(data["waters"], cfg["water_radius"]), col["water"]),
                        name="Interface waters", group="water"))
    rot, pos, origin, fov = fm.view_parts(panel["view"])
    chains = {k: ", ".join(sorted({a.chain for a in data[k]})) for k in ("front", "back")}
    return {"code": panel["code"], "title": panel["title"], "n_waters": int(len(data["waters"])),
            "chains": chains, "carve": panel["surface_carve_cutoff"],
            "view": {"rotation": rot.ravel().tolist(), "position": pos.tolist(), "origin": origin.tolist(),
                     "fov": fov},
            "view_source": panel["view_source"], "objects": objects}


PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="data:,">
<title>Figure 6: protein-protein interfaces with interface waters</title>
<style>
body{margin:0;font:14px/1.45 -apple-system,"Segoe UI",Arial,sans-serif;color:#1b1b19;background:#f4f3ef}
header{padding:10px 16px 0}
h1{font-size:18px;margin:0 0 4px}
p{margin:4px 0;color:#52514c;max-width:1100px}
#bar{display:flex;flex-wrap:wrap;gap:8px;padding:8px 16px;align-items:center}
button{font:inherit;padding:5px 12px;border:1px solid #b9b7ae;border-radius:5px;background:#fff;cursor:pointer}
button[aria-pressed=true]{background:#1b1b19;color:#fff;border-color:#1b1b19}
label{display:inline-flex;gap:4px;align-items:center}
.sw{display:inline-block;width:12px;height:12px;border-radius:2px;border:1px solid #777}
#grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px;padding:0 16px 16px}
#grid.single{grid-template-columns:minmax(0,1fr)}
figure{margin:0;background:#fff;border:1px solid #d8d6ce;border-radius:6px;padding:8px}
figcaption{font-size:13px}
figcaption b{font-size:14px}
canvas{width:100%;aspect-ratio:1/1;display:block;touch-action:none;cursor:grab}
#grid.single canvas{max-height:78vh;max-width:78vh;margin:0 auto}
#error{color:#a00;padding:0 16px;font-weight:600}
@media (max-width:800px){#grid{grid-template-columns:minmax(0,1fr)}}
</style>
</head>
<body>
<header>
<h1>Figure 6. Interfaces and interface waters in four protein-protein complexes</h1>
<p>Lo Conte, Chothia &amp; Janin (1999). Drag to rotate, scroll to zoom, right-drag or Shift-drag to move, double-click
to reset. The paper's fourth complex, *3 (&beta;-lactamase&ndash;BLIP), was never deposited; <b>PDB 1JTG is a
substitute</b>, a different crystal structure, and enters no table or statistic.</p>
</header>
<div id="bar"></div>
<div id="error"></div>
<div id="grid"></div>
<script id="data" type="application/json">__DATA__</script>
<script>
"use strict";
const DATA = JSON.parse(document.getElementById("data").textContent);
const VS = `attribute vec3 position, normal;
uniform mat3 rotation; uniform vec3 origin, shift; uniform mat4 projection;
varying vec3 vNormal; varying vec3 vPos;
void main(){ vec3 p = rotation*(position-origin)+shift; vNormal = rotation*normal; vPos = p;
  gl_Position = projection*vec4(p,1.0); }`;
const FS = `precision mediump float;
uniform vec3 color; varying vec3 vNormal; varying vec3 vPos;
void main(){ vec3 n = normalize(vNormal); vec3 v = normalize(-vPos); if(dot(n,v)<0.0) n = -n;
  vec3 l = normalize(vec3(0.35,0.45,1.0)); float d = max(dot(n,l),0.0);
  float h = pow(max(dot(n,normalize(l+v)),0.0),40.0);
  gl_FragColor = vec4(color*(0.30+0.40*max(dot(n,v),0.0)+0.35*d)+vec3(0.07*h),1.0); }`;
const hidden = {};
const panels = [];

function fromBase64(text, Type){
  const bin = atob(text), bytes = new Uint8Array(bin.length);
  for(let i=0;i<bin.length;i++) bytes[i] = bin.charCodeAt(i);
  return new Type(bytes.buffer);
}
// row-major 3x3 helpers
function mul(a,b){ const c = new Array(9);
  for(let i=0;i<3;i++) for(let j=0;j<3;j++) c[3*i+j] = a[3*i]*b[j]+a[3*i+1]*b[3+j]+a[3*i+2]*b[6+j];
  return c; }
function rotX(t){ const c=Math.cos(t), s=Math.sin(t); return [1,0,0, 0,c,-s, 0,s,c]; }
function rotY(t){ const c=Math.cos(t), s=Math.sin(t); return [c,0,s, 0,1,0, -s,0,c]; }

function makePanel(d){
  const fig = document.createElement("figure");
  fig.id = "panel-"+d.code;
  const canvas = document.createElement("canvas");
  const cap = document.createElement("figcaption");
  cap.innerHTML = "<b></b><br><span></span>";
  cap.querySelector("b").textContent = d.title;
  cap.querySelector("span").textContent = "Front (blue): chain "+d.chains.front+". Back (green): chain "+d.chains.back+
    ". Surface carved within "+d.carve.toFixed(1)+" Å of the front component. "+d.n_waters+" interface waters.";
  fig.append(canvas, cap);
  document.getElementById("grid").append(fig);
  const gl = canvas.getContext("webgl", {antialias:true, preserveDrawingBuffer:true});
  if(!gl){ throw new Error("WebGL is not available in this browser."); }
  if(!gl.getExtension("OES_element_index_uint")) throw new Error("WebGL 32-bit indices are not supported.");
  const prog = gl.createProgram();
  for(const [type, src] of [[gl.VERTEX_SHADER, VS], [gl.FRAGMENT_SHADER, FS]]){
    const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
    if(!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    gl.attachShader(prog, s);
  }
  gl.linkProgram(prog);
  if(!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(prog));
  gl.useProgram(prog);
  const loc = {};
  for(const n of ["rotation","origin","shift","projection","color"]) loc[n] = gl.getUniformLocation(prog, n);
  loc.position = gl.getAttribLocation(prog, "position");
  loc.normal = gl.getAttribLocation(prog, "normal");
  const objects = d.objects.map(o => {
    const buf = (target, arr) => { const b = gl.createBuffer(); gl.bindBuffer(target, b);
      gl.bufferData(target, arr, gl.STATIC_DRAW); return b; };
    const index = fromBase64(o.index, Uint32Array);
    return {group:o.group, color:o.color, count:index.length,
      position: buf(gl.ARRAY_BUFFER, fromBase64(o.position, Float32Array)),
      normal: buf(gl.ARRAY_BUFFER, fromBase64(o.normal, Float32Array)),
      index: buf(gl.ELEMENT_ARRAY_BUFFER, index)};
  });
  const state = {};
  const reset = () => { state.rotation = d.view.rotation.slice(); state.shift = d.view.position.slice(); };
  function draw(){
    const size = Math.max(1, Math.round(canvas.clientWidth*(window.devicePixelRatio||1)));
    if(canvas.width !== size){ canvas.width = size; canvas.height = size; }
    gl.viewport(0,0,size,size);
    gl.clearColor(1,1,1,1); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT); gl.enable(gl.DEPTH_TEST);
    const f = 1/Math.tan(d.view.fov*Math.PI/360), dist = -state.shift[2];
    const near = Math.max(1, dist-150), far = dist+150;
    gl.uniformMatrix4fv(loc.projection, false, [f,0,0,0, 0,f,0,0,
      0,0,(far+near)/(near-far),-1, 0,0,2*far*near/(near-far),0]);
    const r = state.rotation;
    gl.uniformMatrix3fv(loc.rotation, false, [r[0],r[3],r[6], r[1],r[4],r[7], r[2],r[5],r[8]]);
    gl.uniform3fv(loc.origin, d.view.origin);
    gl.uniform3fv(loc.shift, state.shift);
    for(const o of objects){
      if(hidden[o.group]) continue;
      for(const n of ["position","normal"]){
        gl.bindBuffer(gl.ARRAY_BUFFER, o[n]); gl.enableVertexAttribArray(loc[n]);
        gl.vertexAttribPointer(loc[n], 3, gl.FLOAT, false, 0, 0);
      }
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, o.index);
      gl.uniform3fv(loc.color, o.color);
      gl.drawElements(gl.TRIANGLES, o.count, gl.UNSIGNED_INT, 0);
    }
  }
  let drag = null;
  canvas.addEventListener("pointerdown", e => { drag = {x:e.clientX, y:e.clientY, pan:e.shiftKey||e.button===2};
    canvas.setPointerCapture(e.pointerId); });
  canvas.addEventListener("pointerup", () => drag = null);
  canvas.addEventListener("pointercancel", () => drag = null);
  canvas.addEventListener("pointermove", e => {
    if(!drag) return;
    const dx = e.clientX-drag.x, dy = e.clientY-drag.y; drag.x = e.clientX; drag.y = e.clientY;
    if(drag.pan){
      const s = -state.shift[2]*2*Math.tan(d.view.fov*Math.PI/360)/canvas.clientWidth;
      state.shift[0] += dx*s; state.shift[1] -= dy*s;
    } else {
      state.rotation = mul(mul(rotY(dx*0.01), rotX(dy*0.01)), state.rotation);
    }
    draw();
  });
  canvas.addEventListener("contextmenu", e => e.preventDefault());
  canvas.addEventListener("wheel", e => { e.preventDefault();
    state.shift[2] = Math.min(-30, Math.max(-2000, state.shift[2]*Math.exp(e.deltaY*0.001))); draw(); }, {passive:false});
  canvas.addEventListener("dblclick", () => { reset(); draw(); });
  reset();
  return {code:d.code, fig, draw, reset};
}

function show(code){
  const grid = document.getElementById("grid");
  grid.classList.toggle("single", code !== "all");
  for(const p of panels) p.fig.hidden = !(code === "all" || p.code === code);
  for(const b of document.querySelectorAll("button[data-show]")) b.setAttribute("aria-pressed", String(b.dataset.show===code));
  for(const p of panels) if(!p.fig.hidden) p.draw();
}

try{
  for(const d of DATA.panels) panels.push(makePanel(d));
  const bar = document.getElementById("bar");
  const button = (text, fn) => { const b = document.createElement("button"); b.textContent = text;
    b.addEventListener("click", fn); bar.append(b); return b; };
  for(const code of ["all"].concat(DATA.panels.map(p => p.code))){
    button(code === "all" ? "All four" : code.toUpperCase(), () => show(code)).dataset.show = code;
  }
  button("Reset views", () => { for(const p of panels){ p.reset(); p.draw(); } });
  for(const [group, text] of [["front","Front backbone"],["back","Back backbone"],["surface","Surface"],["water","Waters"]]){
    const label = document.createElement("label"), box = document.createElement("input"), sw = document.createElement("span");
    box.type = "checkbox"; box.checked = true; sw.className = "sw";
    const c = DATA.colors[group]; sw.style.background = "rgb("+c.map(x => Math.round(x*255)).join(",")+")";
    box.addEventListener("change", () => { hidden[group] = !box.checked; for(const p of panels) if(!p.fig.hidden) p.draw(); });
    label.append(box, sw, document.createTextNode(text)); bar.append(label);
  }
  // optional: fig6_viewer.html#1jtg opens a single panel
  const wanted = location.hash.slice(1).toLowerCase();
  show(panels.some(p => p.code === wanted) ? wanted : "all");
  window.addEventListener("resize", () => { for(const p of panels) if(!p.fig.hidden) p.draw(); });
}catch(err){
  document.getElementById("error").textContent = "Viewer error: "+err.message;
  console.error(err);
}
</script>
</body>
</html>
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--only", nargs="+", metavar="CODE")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = ap.parse_args()
    if not (RESULTS / "water_interface_waters.csv").exists():
        sys.exit("error: outputs/results/water_interface_waters.csv not found; run python code/interface_waters.py first")
    cfg = fm.settings()
    chosen = [p for p in cfg["panels"] if not a.only or p["code"] in {c.lower() for c in a.only}]
    if not chosen:
        sys.exit("error: no such panel; choose from " + ", ".join(p["code"] for p in cfg["panels"]))
    built = []
    for p in chosen:
        built.append(build_panel(p, cfg))
        print(f"{p['code']}: chains front {built[-1]['chains']['front']} / back {built[-1]['chains']['back']}, "
              f"{built[-1]['n_waters']} interface waters")
    payload = json.dumps({"colors": cfg["colors"], "panels": built}, separators=(",", ":")).replace("</", "<\\/")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(PAGE.replace("__DATA__", payload), encoding="utf-8")
    print(f"wrote {rel(a.out)} ({a.out.stat().st_size / 1e6:.1f} MB); open it in Google Chrome")
    return 0


if __name__ == "__main__":
    sys.exit(main())
