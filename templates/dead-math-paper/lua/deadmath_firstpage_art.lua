-- deadmath_firstpage_art.lua: formal-eyes report Cypher Stack cellular-automata
-- logo (NL = 32, Rule 247 run down, maxleaf = 2 quadtree, HZ.live = 0.8 cell
-- fill) seeded deterministically from the manuscript's SHA-256 digest, rendered
-- in a black, grey, red, and yellow palette.

local SHA = require("deadmath_sha256")
local L = require("sexy_logo")
local S = require("sexy_skyline")
local A = require("sexy_ca")
local HZ = require("sexy_horizon")
local ink = require("sexy_ink")
local hex = ink.hex

local M = {}

local BP = 72.0 / 2.54
local NL = 32
local MAXLEAF = 2
local LEAFLIVE = 0.25
local RED_PRIMES = { 7, 11, 13 }
local YELLOW_PRIMES = { 5, 7, 11 }
local fmt = string.format
local concat = table.concat

-- Five-step base ramp (black to ash grey, darkest first) plus shade-matched
-- red and yellow accent ramps.
M.PAL = {
  greys = {
    hex("#141417"),
    hex("#27272a"),
    hex("#45454d"),
    hex("#686873"),
    hex("#8c8c98"),
  },
  reds = {
    hex("#7f1d1d"),
    hex("#991b1b"),
    hex("#b91c1c"),
    hex("#dc2626"),
    hex("#ef4444"),
  },
  yellows = {
    hex("#a16207"),
    hex("#ca8a04"),
    hex("#eab308"),
    hex("#f59e0b"),
    hex("#facc15"),
  },
}

-- Active manuscript digest state shared across first-page art and marginalia.
M.state = {
  hash = nil,
  source = nil,
  stats = nil,
}

function M.init(opt)
  opt = opt or {}
  local h, src = SHA.resolve(opt.hash or "auto", opt.source_file)
  M.state.hash = h
  M.state.source = src
  return h, src
end

function M.current_hash()
  if not M.state.hash then M.init() end
  return M.state.hash
end

local function log_emblem(text)
  if texio then texio.write_nl("log", "[deadmath-paper] emblem: " .. text) end
end

local function new_batch()
  local buckets = {}
  local order = {}
  local count = 0

  local function add(x_cm, y_cm, w_cm, h_cm, col)
    local key = fmt("%.3f %.3f %.3f", col[1], col[2], col[3])
    local b = buckets[key]
    if not b then
      b = {}
      buckets[key] = b
      order[#order + 1] = key
    end
    b[#b + 1] = fmt("%.2f %.2f %.2f %.2f re", x_cm * BP, y_cm * BP, w_cm * BP, h_cm * BP)
    count = count + 1
  end

  local function serialize()
    local parts = { "q" }
    for _, key in ipairs(order) do
      parts[#parts + 1] = key .. " rg"
      parts[#parts + 1] = concat(buckets[key], " ") .. " f"
    end
    parts[#parts + 1] = "Q"
    return concat(parts, "\n"), count
  end

  return { add = add, serialize = serialize }
end

-- Recolor deterministic prime counts of live quadtree leaves to shade-matched
-- red and yellow accents using a single xorshift32 Fisher-Yates shuffle.
local function apply_red_yellow_accents(leaves, accent_seed)
  local total = #leaves
  if total == 0 then return 0, 0 end
  local n_red = math.min(RED_PRIMES[(accent_seed % #RED_PRIMES) + 1], total)
  local n_yellow = math.min(YELLOW_PRIMES[((accent_seed >> 3) % #YELLOW_PRIMES) + 1], total - n_red)
  local pick = n_red + n_yellow

  local idx = {}
  for i = 1, total do idx[i] = i end
  local state = accent_seed & 0xffffffff
  if state == 0 then state = 0x517cc1b7 end

  for k = 1, pick do
    state = (state ~ ((state << 13) & 0xffffffff)) & 0xffffffff
    state = (state ~ (state >> 17)) & 0xffffffff
    state = (state ~ ((state << 5) & 0xffffffff)) & 0xffffffff
    local j = k + (state % (total - k + 1))
    idx[k], idx[j] = idx[j], idx[k]
    local leaf = leaves[idx[k]]
    if k <= n_red then
      leaf.col = M.PAL.reds[leaf.shade]
    else
      leaf.col = M.PAL.yellows[leaf.shade]
    end
  end
  return n_red, n_yellow
end

-- Build all PDF operators for the formal-eyes Cypher Stack logo drawn inside
-- [x0, x0 + side_cm] x [y0, y0 + side_cm].
function M.build_logo_pdf(x0, y0, side_cm, hash_hex)
  local h = hash_hex or M.current_hash()
  local logo_seed = (SHA.hash32(h, 0x13579bdf) % 100000) + 1
  local accent_seed = SHA.hash32(h, 0x517cc1b7)

  local rng = ink.rng(logo_seed * 7919 + S.stream)
  S.advance(rng, 108)

  local mask = L.grid(NL, NL)
  local field = A.field(247, mask, "down", 1, 0.05, rng)
  local raw_leaves = S.leaves(mask, field, MAXLEAF, LEAFLIVE)

  local live_leaves = {}
  local hist = { [1] = 0, [2] = 0 }
  local k = 0
  for _, q in ipairs(raw_leaves) do
    if q.live then
      k = k + 1
      local shade = ((k - 1) % #M.PAL.greys) + 1
      live_leaves[#live_leaves + 1] = {
        x = q.x,
        y = q.y,
        s = q.s,
        shade = shade,
        col = M.PAL.greys[shade],
      }
      hist[q.s] = (hist[q.s] or 0) + 1
    end
  end

  local n_red, n_yellow = apply_red_yellow_accents(live_leaves, accent_seed)

  local live_fill = HZ.live
  local span = NL - (1.0 - live_fill)
  local cell = side_cm / span
  local gap = cell * (1.0 - live_fill)
  local batch = new_batch()

  for _, q in ipairs(live_leaves) do
    local w = q.s * cell - gap
    batch.add(x0 + q.x * cell, y0 + q.y * cell, w, w, q.col)
  end

  local pdf_data, total_rects = batch.serialize()
  M.state.stats = {
    hash = h,
    logo_seed = logo_seed,
    total_rects = total_rects,
    leaves_1x1 = hist[1] or 0,
    leaves_2x2 = hist[2] or 0,
    red_accents = n_red,
    yellow_accents = n_yellow,
  }
  log_emblem(fmt(
    "formal-eyes cypherstack NL=%d rule=247 rects=%d (1x1:%d 2x2:%d) red=%d yellow=%d",
    NL, total_rects, hist[1] or 0, hist[2] or 0, n_red, n_yellow
  ))
  return pdf_data
end

-- Backwards-compatible alias for any caller referencing the earlier function name.
M.build_skull_pdf = M.build_logo_pdf

-- Emit the Cypher Stack logo directly into the current TeX box of size side_cm x side_cm.
function M.draw_emblem_box(side_cm, hash_opt)
  if hash_opt and hash_opt ~= "" then M.init({ hash = hash_opt }) end
  local pdf_data = M.build_logo_pdf(0.0, 0.0, side_cm, M.current_hash())
  local n = node.new("whatsit", "pdf_literal")
  n.mode = 0
  n.data = pdf_data
  node.write(n)
end

return M
