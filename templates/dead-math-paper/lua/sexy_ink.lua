-- sexy_ink.lua: drawing core of sexy-sidebars.
-- Designs work in centimeters, origin at the lower-left corner of the band,
-- y up. Paths become PDF operators in numbered layers. flush() writes the
-- layers as one pdf_literal node and queues the text labels for TeX.
-- Technique credit: kevinraymond/florilegium (MIT), see NOTICE.

local M = {}

local fmt, floor, sqrt, sin, cos, pi, abs, max, min =
  string.format, math.floor, math.sqrt, math.sin, math.cos, math.pi, math.abs, math.max, math.min
local concat = table.concat
local BP = 72 / 2.54                       -- bp per cm

-- ---------------------------------------------------------------- random
-- murmur3 finalizer on a Weyl sequence: identical on every platform
function M.rng(seed)
  local s = floor(seed) & 0xffffffff
  local r = {}
  function r.u()
    s = (s + 0x9E3779B9) & 0xffffffff
    local z = s
    z = ((z ~ (z >> 16)) * 0x85EBCA6B) & 0xffffffff
    z = ((z ~ (z >> 13)) * 0xC2B2AE35) & 0xffffffff
    z = z ~ (z >> 16)
    return z / 4294967296
  end
  function r.range(a, b) return a + (b - a) * r.u() end
  function r.sym(a) return a * (2 * r.u() - 1) end
  function r.int(a, b) return a + floor((b - a + 1) * r.u()) end
  function r.chance(p) return r.u() < p end
  function r.pick(t) return t[1 + floor(#t * r.u())] end
  function r.normal()
    local u1 = max(r.u(), 1e-12)
    return sqrt(-2 * math.log(u1)) * cos(2 * pi * r.u())
  end
  function r.fork() return M.rng(floor(r.u() * 4294967295)) end
  return r
end

-- ---------------------------------------------------------------- color
-- colors are { r, g, b } in 0..1
function M.hex(h)
  h = h:gsub("#", "")
  return { tonumber(h:sub(1, 2), 16) / 255, tonumber(h:sub(3, 4), 16) / 255, tonumber(h:sub(5, 6), 16) / 255 }
end
function M.mix(a, b, t)
  t = max(0, min(1, t))
  return { a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t, a[3] + (b[3] - a[3]) * t }
end
-- piecewise-linear ramp through a list of colors, t in 0..1
function M.ramp(stops, t)
  t = max(0, min(1, t)) * (#stops - 1)
  local i = min(#stops - 2, floor(t))
  return M.mix(stops[i + 1], stops[i + 2], t - i)
end

local function rgb(c, stroke)
  return fmt(stroke and "%.3f %.3f %.3f RG" or "%.3f %.3f %.3f rg", c[1], c[2], c[3])
end

-- ---------------------------------------------------------------- canvas
local ANCHOR = {
  c = "center", w = "west", e = "east", n = "north", s = "south",
  nw = "north west", ne = "north east", sw = "south west", se = "south east",
}

function M.canvas(W, H)
  local c = { W = W, H = H }
  local layers, cur, path, labels = {}, 1, {}, {}

  local function P(x, y) return fmt("%.1f %.1f", x * BP, y * BP) end
  local function put(s)
    local b = layers[cur]
    if not b then b = {} layers[cur] = b end
    b[#b + 1] = s
  end
  local function take() local s = concat(path, " ") path = {} return s end

  function c.layer(n) cur = n end

  -- path construction
  function c.moveto(x, y) path[#path + 1] = P(x, y) .. " m" end
  function c.lineto(x, y) path[#path + 1] = P(x, y) .. " l" end
  function c.curveto(x1, y1, x2, y2, x3, y3)
    path[#path + 1] = P(x1, y1) .. " " .. P(x2, y2) .. " " .. P(x3, y3) .. " c"
  end
  function c.close() path[#path + 1] = "h" end
  function c.rect(x, y, w, h) path[#path + 1] = P(x, y) .. fmt(" %.1f %.1f re", w * BP, h * BP) end
  function c.poly(pts, closed)
    path[#path + 1] = P(pts[1][1], pts[1][2]) .. " m"
    for i = 2, #pts do path[#path + 1] = P(pts[i][1], pts[i][2]) .. " l" end
    if closed then path[#path + 1] = "h" end
  end
  -- Catmull-Rom through the points, as Beziers
  function c.smooth(pts, closed)
    local n = #pts
    if n < 3 then return c.poly(pts, closed) end
    local function at(i)
      if closed then return pts[(i - 1) % n + 1] end
      return pts[max(1, min(n, i))]
    end
    path[#path + 1] = P(pts[1][1], pts[1][2]) .. " m"
    for i = 1, closed and n or n - 1 do
      local p0, p1, p2, p3 = at(i - 1), at(i), at(i + 1), at(i + 2)
      path[#path + 1] = P(p1[1] + (p2[1] - p0[1]) / 6, p1[2] + (p2[2] - p0[2]) / 6) .. " " ..
        P(p2[1] - (p3[1] - p1[1]) / 6, p2[2] - (p3[2] - p1[2]) / 6) .. " " .. P(p2[1], p2[2]) .. " c"
    end
    if closed then path[#path + 1] = "h" end
  end
  function c.ellipse(x, y, rx, ry)
    ry = ry or rx
    local kx, ky = 0.5523 * rx, 0.5523 * ry
    path[#path + 1] = P(x + rx, y) .. " m " ..
      P(x + rx, y + ky) .. " " .. P(x + kx, y + ry) .. " " .. P(x, y + ry) .. " c " ..
      P(x - kx, y + ry) .. " " .. P(x - rx, y + ky) .. " " .. P(x - rx, y) .. " c " ..
      P(x - rx, y - ky) .. " " .. P(x - kx, y - ry) .. " " .. P(x, y - ry) .. " c " ..
      P(x + kx, y - ry) .. " " .. P(x + rx, y - ky) .. " " .. P(x + rx, y) .. " c h"
  end
  function c.circle(x, y, r) c.ellipse(x, y, r, r) end
  -- circular arc from angle a0 to a1 (degrees), as a polyline of short chords
  function c.arc(x, y, r, a0, a1, move)
    local n = max(2, floor(abs(a1 - a0) / 4) + 1)
    for i = 0, n do
      local a = (a0 + (a1 - a0) * i / n) * pi / 180
      local px, py = x + r * cos(a), y + r * sin(a)
      if i == 0 and move ~= false then c.moveto(px, py) else c.lineto(px, py) end
    end
  end

  -- painting
  function c.fill(col) put(rgb(col) .. " " .. take() .. " f") end
  -- w in bp. o: dash = {on, off} in bp, cap = 0 butt / 1 round / 2 square, join = 0 miter / 1 round
  function c.stroke(col, w, o)
    o = o or {}
    local s = fmt("%d J %d j %.2f w ", o.cap or 0, o.join or 0, w)
    s = s .. (o.dash and fmt("[%.2f %.2f] 0 d ", o.dash[1], o.dash[2]) or "[] 0 d ")
    put("q " .. rgb(col, true) .. " " .. s .. take() .. " S Q")
  end
  function c.clip() put("q " .. take() .. " W n") end
  function c.unclip() put("Q") end

  -- one-call shapes
  function c.frect(x, y, w, h, col) c.rect(x, y, w, h) c.fill(col) end
  function c.srect(x, y, w, h, col, lw, o) c.rect(x, y, w, h) c.stroke(col, lw, o) end
  function c.fcircle(x, y, r, col) c.circle(x, y, r) c.fill(col) end
  function c.scircle(x, y, r, col, lw, o) c.circle(x, y, r) c.stroke(col, lw, o) end
  function c.line(x1, y1, x2, y2, col, lw, o) c.moveto(x1, y1) c.lineto(x2, y2) c.stroke(col, lw, o) end
  function c.spoly(pts, col, lw, closed, o) c.poly(pts, closed) c.stroke(col, lw, o) end
  function c.fpoly(pts, col) c.poly(pts, true) c.fill(col) end

  -- text labels are set by TeX. size in pt, anchor one of c w e n s nw ne sw se, rot in degrees
  function c.text(x, y, str, o)
    o = o or {}
    labels[#labels + 1] = { x = x, y = y, s = str, size = o.size or 5, col = o.col or { 1, 1, 1 },
      anchor = o.anchor or "c", rot = o.rot or 0, fill = o.fill }
  end

  -- write the layers as one literal, then the labels as TikZ nodes
  function c.flush(bg)
    local keys = {}
    for k in pairs(layers) do keys[#keys + 1] = k end
    table.sort(keys)
    local parts = { fmt("q 0 0 %.1f %.1f re W n", W * BP, H * BP) }
    for _, k in ipairs(keys) do parts[#parts + 1] = concat(layers[k], "\n") end
    parts[#parts + 1] = "Q"
    local n = node.new("whatsit", "pdf_literal")
    n.mode = 0
    n.data = concat(parts, "\n")
    node.write(n)
    local out = {}
    for _, l in ipairs(labels) do
      local s = l.s:gsub("[%%#_&$]", "\\%0")
      local f = ""
      if l.fill then
        out[#out + 1] = fmt("\\definecolor{sexyfill}{rgb}{%.3f,%.3f,%.3f}", l.fill[1], l.fill[2], l.fill[3])
        f = ",fill=sexyfill"
      end
      out[#out + 1] = fmt(
        "\\node[anchor=%s,inner sep=%s,outer sep=0pt,rotate=%.1f%s] at (%.3fcm,%.3fcm) " ..
        "{\\color[rgb]{%.3f,%.3f,%.3f}\\sexylabelfont\\fontsize{%.2fpt}{%.2fpt}\\selectfont %s};",
        ANCHOR[l.anchor], l.fill and "1pt" or "0pt", l.rot, f, l.x, l.y, l.col[1], l.col[2], l.col[3], l.size, l.size * 1.15, s)
    end
    if #out > 0 then
      tex.sprint(luatexbase.registernumber("catcodetable@atletter"), concat(out, "\n"))
    end
    layers, labels = {}, {}
    return #parts
  end

  return c
end

return M
