-- sexy_logo.lua: the Cypher Stack logo mask sampled onto a cell grid.
-- Grids are indexed g[j][i]: i = 1 is the left column, j = 1 is the bottom row,
-- the same orientation as a design's page coordinates (y up).

local src = require("cypherstack_mask")

local L = { n = src.n }

-- the mask as 0/1, row l = 1 at the bottom
local bits = {}
for l = 1, src.n do
  local row, t = src.rows[src.n - l + 1], {}
  for k = 1, src.n do t[k] = (row:byte(k) == 35) and 1 or 0 end
  bits[l] = t
end

-- overlap weights of the nx cells of a grid with the n source cells
local function weights(nx)
  local n, w = src.n, {}
  for i = 1, nx do
    local a, b = (i - 1) / nx * n, i / nx * n
    local list = {}
    for k = math.floor(a) + 1, math.min(n, math.ceil(b)) do
      local ov = math.min(b, k) - math.max(a, k - 1)
      if ov > 0 then list[#list + 1] = { k, ov / (b - a) } end
    end
    w[i] = list
  end
  return w
end

-- cover(nx, ny): the share of each cell that lies in the logo, 0 to 1
function L.cover(nx, ny)
  ny = ny or nx
  local wx, wy = weights(nx), weights(ny)
  local g = {}
  for j = 1, ny do
    local row = {}
    for i = 1, nx do
      local s = 0
      for _, a in ipairs(wy[j]) do
        for _, b in ipairs(wx[i]) do s = s + a[2] * b[2] * bits[a[1]][b[1]] end
      end
      row[i] = s
    end
    g[j] = row
  end
  return g
end

-- grid(nx, ny): true for a cell more than half inside the logo
function L.grid(nx, ny)
  local c = L.cover(nx, ny)
  local g = {}
  for j = 1, #c do
    g[j] = {}
    for i = 1, #c[j] do g[j][i] = c[j][i] > 0.5 end
  end
  return g
end

-- dist(g): for each cell the chessboard distance in cells to the nearest cell of
-- the mask g, 0 inside it. Two passes, capped at 99.
function L.dist(g)
  local ny, nx = #g, #g[1]
  local d = {}
  for j = 1, ny do
    d[j] = {}
    for i = 1, nx do d[j][i] = g[j][i] and 0 or 99 end
  end
  for j = 1, ny do
    for i = 1, nx do
      local v = d[j][i]
      if j > 1 then v = math.min(v, d[j - 1][i] + 1) end
      if i > 1 then v = math.min(v, d[j][i - 1] + 1) end
      if j > 1 and i > 1 then v = math.min(v, d[j - 1][i - 1] + 1) end
      if j > 1 and i < nx then v = math.min(v, d[j - 1][i + 1] + 1) end
      d[j][i] = v
    end
  end
  for j = ny, 1, -1 do
    for i = nx, 1, -1 do
      local v = d[j][i]
      if j < ny then v = math.min(v, d[j + 1][i] + 1) end
      if i < nx then v = math.min(v, d[j][i + 1] + 1) end
      if j < ny and i < nx then v = math.min(v, d[j + 1][i + 1] + 1) end
      if j < ny and i > 1 then v = math.min(v, d[j + 1][i - 1] + 1) end
      d[j][i] = v
    end
  end
  return d
end

-- order(nx): the position of each cell along a generalized Hilbert curve through
-- the nx by nx square, 0 at the start of the curve to 1 at its end, as t[j][i]
function L.order(nx)
  local cells = {}
  require("sexy_hilbert").gilbert(cells, 0, 0, nx, 0, 0, nx)
  local t = {}
  for j = 1, nx do t[j] = {} end
  local m = #cells
  for k, c in ipairs(cells) do
    t[nx - c[2]][c[1] + 1] = (k - 1) / (m - 1)       -- the curve counts y down
  end
  return t
end

return L
