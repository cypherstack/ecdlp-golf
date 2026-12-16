-- sexy_horizon.lua: the two edge automata of design_horizon, as the logo designs reuse them.
-- The foot is a row of rule 90 pyramids standing on the bottom edge, the fringe a
-- rule 30 strip up the left edge. Both thin out with distance from the corner.

local F = require("sexy_frame")
local A = require("sexy_ca")
local hex = require("sexy_ink").hex

local H = {}
H.c = 0.1                                   -- cell pitch, cm
H.live = 0.8                                -- the filled part of a cell
H.R = 20                                    -- rows of the foot
H.pal = { r90 = hex("#27358f"), r30 = hex("#d4481c") }

-- the seed row of the foot: five pyramids
function H.foot_seeds(rng, n) return A.seeds(rng, n, 5, 6) end

-- Draw rows r0 + 1 .. r0 + R of the field g as the foot, the first of them
-- at the top of the strip and the last on the page edge. col is a color, or a
-- function of the cell (x in cm, depth 0 at the edge to 1 at the apex) that
-- returns one. keep is the thinning the pyramids always had. c and R, the cell
-- pitch and the rows, default to H.c and H.R.
function H.draw_foot(C, rng, g, r0, n, W, col, c, R)
  c, R = c or H.c, R or H.R
  for r = 1, R do
    local dist = R - r
    for i = 1, n do
      if g[r0 + r][i] == 1 then
        local x = (i - 1) * c
        local keep = math.min(1, 1.6 * (1 - dist / R) ^ 0.7) * (0.75 + 0.25 * math.exp(-x / (0.7 * W)))
        if rng.chance(keep) then
          local a = 0.4 + 0.6 * (1 - dist / R) ^ 0.7
          local k = type(col) == "function" and col(x, dist / R) or col
          C.frect(x, dist * c, c * H.live, c * H.live, F.tint(k, a))
        end
      end
    end
  end
end

-- the rule 30 fringe up the left edge, nine cells deep
function H.draw_fringe(C, rng, Hpage, col)
  local c, Rl = H.c, 9
  local ny = math.floor(Hpage / c)
  local g = A.evolve(30, ny, Rl, A.seeds(rng, ny, 40, 3))
  for j = 1, Rl do
    local dist = Rl - j
    for i = 1, ny do
      if g[j][i] == 1 then
        local y = (i - 1) * c
        local keep = math.min(1, 1.5 * (1 - dist / Rl) ^ 0.7) * math.exp(-y / (0.16 * Hpage))
        if rng.chance(keep) then
          C.frect(dist * c, y, c * H.live, c * H.live, F.tint(col, 0.45 + 0.55 * (1 - dist / Rl)))
        end
      end
    end
  end
end

-- Draw a 0/1 field g[j][i] with its lower-left corner at (x0, y0) cm, one cell
-- per pitch c. col(i, j) gives the color of a live cell.
function H.draw_cells(C, g, x0, y0, c, live, col)
  for j = 1, #g do
    for i = 1, #g[j] do
      if g[j][i] == 1 then
        C.frect(x0 + (i - 1) * c, y0 + (j - 1) * c, c * live, c * live, col(i, j))
      end
    end
  end
end

return H
