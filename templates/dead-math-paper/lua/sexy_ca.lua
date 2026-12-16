-- sexy_ca.lua: cellular automaton kernels shared by the logo designs.
-- Grids are g[j][i], i the column, j the row, matching sexy_logo. A mask is a
-- grid of booleans: a cell outside it stays dead. Randomness comes from the
-- design's rng, so one seed gives one picture.

local A = {}

-- ---------------------------------------------------------------- elementary
-- One step of an elementary rule on a ring of n cells. A cell where gate is
-- false is forced to 0.
function A.step1d(rule, prev, n, gate)
  local row = {}
  for i = 1, n do
    local l, c, r = prev[(i - 2) % n + 1], prev[i], prev[i % n + 1]
    row[i] = (rule >> (l * 4 + c * 2 + r)) & 1
    if gate and not gate(i) then row[i] = 0 end
  end
  return row
end

-- Rows of an elementary automaton, row 1 is the seed row. opt.gate(i, r) is
-- false where a cell is forced dead, opt.inject(r, row) may change a row once
-- it is computed (nucleation, extra seeds).
function A.evolve(rule, n, rows, first, opt)
  opt = opt or {}
  local g = { first }
  for r = 2, rows do
    local gate = opt.gate and function(i) return opt.gate(i, r) end
    local row = A.step1d(rule, g[r - 1], n, gate)
    if opt.inject then opt.inject(r, row) end
    g[r] = row
  end
  return g
end

-- a seed row of count single cells spread over n, each moved by up to jitter
function A.seeds(rng, n, count, jitter)
  local s = {}
  for i = 1, n do s[i] = 0 end
  for k = 1, count do
    local i = math.floor((k - 0.5) / count * n + rng.sym(jitter)) % n + 1
    s[i] = 1
  end
  return s
end


-- An elementary automaton run inside a mask, in one of four directions of time:
-- "down" (top row first), "up", "left" (right column first) or "right". A cell
-- outside the mask stays dead, so the pattern lives only in the logo. Where the
-- cell upstream of a mask cell is outside the mask, the mask edge is a source:
-- that cell starts alive with probability pe. Inside, every cell flips with
-- probability q (nucleation), so thin arms do not die out. Returns g[j][i] of
-- 0 and 1 in the mask's own orientation.
function A.field(rule, mask, dir, pe, q, rng)
  local ny, nx = #mask, #mask[1]
  local rows, cols                                   -- time steps, cells per step
  local at                                           -- at(r, s): mask cell of step r, place s
  local put                                          -- put(g, r, s, v): write back
  if dir == "down" then
    rows, cols = ny, nx
    at = function(r, s) return mask[ny - r + 1][s] end
    put = function(g, r, s, v) g[ny - r + 1][s] = v end
  elseif dir == "up" then
    rows, cols = ny, nx
    at = function(r, s) return mask[r][s] end
    put = function(g, r, s, v) g[r][s] = v end
  elseif dir == "left" then
    rows, cols = nx, ny
    at = function(r, s) return mask[s][nx - r + 1] end
    put = function(g, r, s, v) g[s][nx - r + 1] = v end
  else
    rows, cols = nx, ny
    at = function(r, s) return mask[s][r] end
    put = function(g, r, s, v) g[s][r] = v end
  end
  local first = {}
  for s = 1, cols do first[s] = 0 end
  local function nucleate(r, row)
    for s = 1, cols do
      if at(r, s) then
        local up = r > 1 and function(x) return x >= 1 and x <= cols and at(r - 1, x) end or function() return false end
        if not (up(s) or up(s - 1) or up(s + 1)) then
          if rng.chance(pe) then row[s] = 1 end
        elseif rng.chance(q) then
          row[s] = 1 - row[s]
        end
      end
    end
  end
  nucleate(1, first)
  local rowsT = A.evolve(rule, cols, rows, first, {
    gate = function(s, r) return at(r, s) end,
    inject = nucleate })
  local g = {}
  for j = 1, ny do
    g[j] = {}
    for i = 1, nx do g[j][i] = 0 end
  end
  for r = 1, rows do
    for s = 1, cols do put(g, r, s, rowsT[r][s]) end
  end
  return g
end

-- ---------------------------------------------------------------- Life-like
-- birth and survive are sets given as strings of digits, "3" and "23" for Life.
local function digits(s)
  local t = {}
  for d in s:gmatch("%d") do t[tonumber(d)] = true end
  return t
end

-- a random soup of density p inside the mask
function A.soup(rng, mask, p)
  local g = {}
  for j = 1, #mask do
    g[j] = {}
    for i = 1, #mask[1] do g[j][i] = (mask[j][i] and rng.chance(p)) and 1 or 0 end
  end
  return g
end

-- one generation of a Moore neighbourhood Life-like rule, cells outside the mask dead
function A.life(g, mask, birth, survive)
  local B, S = digits(birth), digits(survive)
  local ny, nx = #g, #g[1]
  local out = {}
  for j = 1, ny do
    local row, up, dn, me = {}, g[j + 1], g[j - 1], g[j]
    for i = 1, nx do
      if mask[j][i] then
        local n = 0
        for di = -1, 1 do
          local x = i + di
          if x >= 1 and x <= nx then
            if up then n = n + up[x] end
            if dn then n = n + dn[x] end
            if di ~= 0 then n = n + me[x] end
          end
        end
        if me[i] == 1 then row[i] = S[n] and 1 or 0 else row[i] = B[n] and 1 or 0 end
      else
        row[i] = 0
      end
    end
    out[j] = row
  end
  return out
end

-- ---------------------------------------------------------------- cyclic
-- random states 0 .. k-1 inside the mask, -1 outside
function A.cyclic_soup(rng, mask, k)
  local g = {}
  for j = 1, #mask do
    g[j] = {}
    for i = 1, #mask[1] do g[j][i] = mask[j][i] and rng.int(0, k - 1) or -1 end
  end
  return g
end

-- one step of the cyclic automaton: a cell moves to the next state when at least
-- threshold of the cells within radius (a square neighbourhood, centre excluded)
-- already hold that state
function A.cyclic(g, k, threshold, radius)
  radius = radius or 1
  local ny, nx = #g, #g[1]
  local out = {}
  for j = 1, ny do
    local row = {}
    for i = 1, nx do
      local s = g[j][i]
      if s < 0 then
        row[i] = -1
      else
        local nxt, n = (s + 1) % k, 0
        for dj = -radius, radius do
          local r = g[j + dj]
          if r then
            for di = -radius, radius do
              if (di ~= 0 or dj ~= 0) and r[i + di] == nxt then n = n + 1 end
            end
          end
        end
        row[i] = (n >= threshold) and nxt or s
      end
    end
    out[j] = row
  end
  return out
end

return A
