-- sexy_skyline.lua: the skyline family. Horizon's rule 90 pyramids on the foot of the
-- page, and the Cypher Stack logo as an automaton above them, in rainbow. One module
-- holds the placement, the colors and the cell size, so the designs of the family
-- differ only in the automaton of the logo.
--
-- Placement: the logo square is centred on the page and centred vertically halfway
-- between the rule under the title and the date line of gallery/cover.tex (F.cover).
-- Cells: twice the 0.1 cm of skyline, 0.2 cm, in the logo and in the foot. The logo
-- keeps its 52 cells across and so is 10.4 cm square. The foot keeps its depth of
-- 2 cm, so it has 10 rows of 108 cells. The foot is the cyan/turquoise of skyline's
-- logo. Each live cell of the logo takes the next color of the cycle red, orange,
-- yellow, green, blue, violet: a counter starts at 0 and is incremented once per
-- live cell, scanning the bottom row first and each row from left to right, and the
-- color is the counter modulo 6.

local F = require("sexy_frame")
local L = require("sexy_logo")
local A = require("sexy_ca")
local HZ = require("sexy_horizon")
local ink = require("sexy_ink")
local hex = ink.hex

local S = {}
S.c = 0.2                                   -- cell side, cm
S.NL = 52                                   -- logo cells across
S.R = 10                                    -- rows of the foot
S.stream = 1                                -- the one random stream of the family, so a seed gives one foot
S.teal = hex("#0e7c86")                     -- skyline's logo color, D.pal.r30 there
-- red, orange, yellow, green, blue, violet: the spectrum of sexy_frame without its cyan
S.roygbv = { F.spectrum[1], F.spectrum[2], F.spectrum[3], F.spectrum[4], F.spectrum[6], F.spectrum[7] }
S.maxleaf = 4                               -- largest quadtree leaf, in cells
S.leaflive = 0.25                           -- share of live cells that makes a leaf live
-- five lightness steps of the foot's teal, darkest first: the teal's OKLab hue
-- (205 degrees) and chroma 0.089 at lightness 0.416 to 0.656 in steps of 0.06, the two
-- darkest with the chroma reduced to stay inside sRGB. The lightest is 3.0 to 1 on white.
S.teals = { hex("#00575e"), hex("#006972"), hex("#0e7c86"), hex("#2c8e98"), hex("#43a1ab") }

-- cm from the bottom edge of the line halfway between the title rule and the date
function S.mid(H) return H - (F.cover.rule2 + F.cover.date) / 2 end

-- a color source: call number k, counting from 0, returns color k mod 6 of the six
function S.rainbow()
  local k = -1
  return function()
    k = k + 1
    return F.tint(S.roygbv[k % 6 + 1], 0.95)
  end
end

-- a color source: call number k, counting from 0, returns color k mod #list of the list
function S.cycle(list)
  local k = -1
  return function()
    k = k + 1
    return list[k % #list + 1]
  end
end

-- ---------------------------------------------------------------- automata
-- the logo field of an elementary rule, run up from the foot as skyline's rule 30 was
function S.elementary(rule)
  return function(rng, mask) return A.field(rule, mask, "up", 1, 0.07, rng) end
end

-- a Life-like field: a soup of density p, then gens generations of B/S
function S.lifelike(birth, survive, gens, p)
  return function(rng, mask)
    local g = A.soup(rng, mask, p)
    for _ = 1, gens do g = A.life(g, mask, birth, survive) end
    return g
  end
end

-- ---------------------------------------------------------------- variable cells
-- The leaves of a quadtree over the mask, padded to the next power of two. A block
-- that lies wholly inside the mask is a leaf once it is at most S.maxleaf cells wide,
-- a block wholly outside is dropped, any other block splits in four down to one cell.
-- Cells are large inside the logo and fine along its edge. A leaf is live when at
-- least S.leaflive of its cells are live in the field g. Leaves come in scan order, the
-- bottom row first and each row from left to right: x, y in cells from the lower
-- left corner of the mask, s the width in cells.
function S.leaves(mask, g, maxleaf, leaflive)
  maxleaf, leaflive = maxleaf or S.maxleaf, leaflive or S.leaflive
  local ny, nx = #mask, #mask[1]
  local N = 1
  while N < math.max(nx, ny) do N = N * 2 end
  local ox, oy = (N - nx) // 2, (N - ny) // 2
  local function inside(a, b)
    local i, j = a - ox, b - oy
    return i >= 1 and i <= nx and j >= 1 and j <= ny and mask[j][i]
  end
  local out = {}
  local function split(a, b, s)
    local m, live = 0, 0
    for j = b, b + s - 1 do
      for i = a, a + s - 1 do
        if inside(i, j) then m = m + 1 live = live + g[j - oy][i - ox] end
      end
    end
    if m == 0 then return end
    if s == 1 or (m == s * s and s <= maxleaf) then
      out[#out + 1] = { x = a - 1 - ox, y = b - 1 - oy, s = s, live = live >= leaflive * s * s }
    else
      local h = s // 2
      split(a, b, h) split(a + h, b, h) split(a, b + h, h) split(a + h, b + h, h)
    end
  end
  split(1, 1, N)
  table.sort(out, function(p, q) if p.y ~= q.y then return p.y < q.y end return p.x < q.x end)
  return out
end

-- ---------------------------------------------------------------- the foot
-- the foot of the family: rule 90 from five seed cells moved by up to 3 cells,
-- S.R rows, thinned with distance from the edge, in the teal
S.foot = { rule = 90, seeds = 5, jitter = 3, rows = S.R, thin = true, ink = S.teal }

-- Advance rng past a default foot of n cells, drawing nothing: the draws of
-- A.seeds, then one draw per live cell for its thinning. The logo stream of a
-- seed is the stream after its default foot, so the logo of a seed does not
-- change when the foot does, and a default foot keeps the one stream it had.
function S.advance(rng, n)
  local g = A.evolve(90, n, S.R, A.seeds(rng, n, 5, 3))
  for r = 1, S.R do
    for i = 1, n do if g[r][i] == 1 then rng.u() end end
  end
end

-- draw the foot ft, a table with the fields of S.foot, from its own stream
local function draw_foot(C, rng, ft, n, W, c)
  local g = A.evolve(ft.rule, n, ft.rows, A.seeds(rng, n, ft.seeds, ft.jitter))
  if ft.thin then return HZ.draw_foot(C, rng, g, 0, n, W, ft.ink, c, ft.rows) end
  local R = ft.rows
  for r = 1, R do
    local dist = R - r
    for i = 1, n do
      if g[r][i] == 1 then
        rng.u()                                 -- the draw a thinned foot spends here
        local a = 0.4 + 0.6 * (1 - dist / R) ^ 0.7
        C.frect((i - 1) * c, dist * c, c * HZ.live, c * HZ.live, F.tint(ft.ink, a))
      end
    end
  end
end

-- ---------------------------------------------------------------- the design
-- spec: desc, label (the rule name set beside the logo), field(rng, mask) -> g[j][i],
-- varsize (true: draw the quadtree leaves, not the cells), NL (logo cells across,
-- default S.NL), colors (a list that the counter cycles in place of the rainbow),
-- maxleaf and leaflive (the quadtree's, default S.maxleaf and S.leaflive),
-- foot (fields overriding S.foot), seed and footseed (fixed seeds of the logo and
-- the foot in place of the package's seed: a bred design is one picture)
function S.build(spec)
  local ft = {}
  for k, v in pairs(S.foot) do ft[k] = v end
  for k, v in pairs(spec.foot or {}) do ft[k] = v end
  local D = { frame = true, inset = 1.2, desc = spec.desc, pal = { foot = ft.ink } }

  function D.draw(C, _, env)
    local W, c, NL = env.W, S.c, spec.NL or S.NL
    local seed = spec.seed or env.seed
    local n = math.floor(W / c)
    draw_foot(C, ink.rng((spec.footseed or seed) * 7919 + S.stream), ft, n, W, c)
    local rng = ink.rng(seed * 7919 + S.stream)
    S.advance(rng, n)

    local mask = L.grid(NL, NL)
    local f = spec.field(rng, mask)
    local side, gap = NL * c, c * (1 - HZ.live)
    local ink = side - gap                  -- the last cell of a row stops short of its pitch
    local x0, y0 = (W - ink) / 2, S.mid(env.H) - ink / 2
    local col = spec.colors and S.cycle(spec.colors) or S.rainbow()
    if spec.varsize then
      for _, q in ipairs(S.leaves(mask, f, spec.maxleaf, spec.leaflive)) do
        if q.live then
          C.frect(x0 + q.x * c, y0 + q.y * c, q.s * c - gap, q.s * c - gap, col())
        end
      end
    else
      HZ.draw_cells(C, f, x0, y0, c, HZ.live, col)
    end

    C.text(W - 0.7, 2.2, string.format("RULE %d  %d CELLS", ft.rule, n), { size = 3.4, col = F.grey, anchor = "se" })
    C.text(x0 + side + 0.3, y0, spec.label, { size = 3.4, col = F.grey, anchor = "sw" })
  end

  return D
end

return S
