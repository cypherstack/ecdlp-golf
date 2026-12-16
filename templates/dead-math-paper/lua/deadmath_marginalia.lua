-- deadmath_marginalia.lua: same-family yet visually distinct cellular-automata
-- marginalia for the Dead Math Society research paper class.
--
-- Contrast with Cypher Stack security reports:
--   - Cypher Stack uses teal left-edge Rule-150 climbing pyramids and a dense
--     12-row teal footer across the bottom edge.
--   - Dead Math Society places page-edge marginalia on Page 1 only alongside
--     the Cypher Stack logo (outer-margin stepped lattice, corner registration
--     marks, and lower-right plinth), leaving interior pages clean except for
--     one unified Corner-Brackets (Open Center) CA margin pattern across all
--     theorem, definition, assumption, conjecture, and leanbox environments in
--     jet black, neutral grey, crimson red, and golden yellow.

local SHA = require("deadmath_sha256")
local ART = require("deadmath_firstpage_art")
local A = require("sexy_ca")
local F = require("sexy_frame")
local ink = require("sexy_ink")
local hex = ink.hex

local M = {}

local BP = 72.0 / 2.54
local SP_TO_CM = 2.54 / (72.27 * 65536.0)
local fmt, floor, max, min = string.format, math.floor, math.max, math.min
local concat = table.concat

local PAL = {
  black      = { hex("#141417"), hex("#27272a") },
  grey       = { hex("#45454d"), hex("#686873"), hex("#8c8c98") },
  light_grey = { hex("#d4d4d8"), hex("#e4e4e7") },
  rule_grey  = hex("#a1a1aa"),
  red        = { hex("#991b1b"), hex("#b91c1c"), hex("#dc2626") },
  yellow     = { hex("#ca8a04"), hex("#eab308"), hex("#facc15") },
}

local function emit_batch()
  local buckets, order = {}, {}
  local function rect(x_cm, y_cm, w_cm, h_cm, col)
    local key = fmt("%.3f %.3f %.3f", col[1], col[2], col[3])
    local b = buckets[key]
    if not b then
      b = {}
      buckets[key] = b
      order[#order + 1] = key
    end
    b[#b + 1] = fmt("%.2f %.2f %.2f %.2f re", x_cm * BP, y_cm * BP, w_cm * BP, h_cm * BP)
  end
  local function flush(clip_w, clip_h)
    local parts = {}
    if clip_w and clip_h then
      parts[#parts + 1] = fmt("q 0 0 %.2f %.2f re W n", clip_w * BP, clip_h * BP)
    else
      parts[#parts + 1] = "q"
    end
    for _, key in ipairs(order) do
      parts[#parts + 1] = key .. " rg"
      parts[#parts + 1] = concat(buckets[key], " ") .. " f"
    end
    parts[#parts + 1] = "Q"
    local n = node.new("whatsit", "pdf_literal")
    n.mode = 0
    n.data = concat(parts, "\n")
    node.write(n)
  end
  return { rect = rect, flush = flush }
end

-- Draw an L-shaped square-cell CA corner registration frieze.
-- corner: "tl", "bl", "tr", "br"
local function draw_corner_frieze(B, x_corner, y_corner, sx, sy, arm_cells, pitch, seed, alpha)
  local rng = ink.rng(seed)
  local first = {}
  for i = 1, arm_cells do first[i] = rng.chance(0.45) and 1 or 0 end
  first[1] = 1
  local g = A.evolve(105, arm_cells, 3, first)
  local fill = pitch * 0.78

  for k = 1, arm_cells do
    local fade = 1.0 - (k - 1) / arm_cells
    local a = alpha * (0.28 + 0.72 * fade * fade)
    for d = 1, 2 do
      -- Horizontal arm.
      if g[d][k] == 1 and (d == 1 or k <= arm_cells - 3) then
        local col
        if k == 1 and d == 1 then
          col = PAL.red[2]
        elseif k == 2 and d == 1 then
          col = PAL.yellow[2]
        elseif d == 1 then
          col = (k % 5 == 0) and PAL.red[2] or ((k % 2 == 0) and PAL.black[2] or PAL.grey[1])
        else
          col = PAL.grey[(k % 3) + 1]
        end
        local px = x_corner + sx * (k - 1) * pitch - (sx < 0 and fill or 0)
        local py = y_corner + sy * (d - 1) * pitch - (sy < 0 and fill or 0)
        B.rect(px, py, fill, fill, F.tint(col, a))
      end
      -- Vertical arm (skip shared corner cell k = 1, d = 1).
      if not (k == 1 and d == 1) and g[d + 1][k] == 1 and (d == 1 or k <= arm_cells - 3) then
        local col
        if d == 1 then
          col = (k % 5 == 0) and PAL.yellow[2] or ((k % 2 == 0) and PAL.black[2] or PAL.grey[1])
        else
          col = PAL.grey[((k + 1) % 3) + 1]
        end
        local px = x_corner + sx * (d - 1) * pitch - (sx < 0 and fill or 0)
        local py = y_corner + sy * (k - 1) * pitch - (sy < 0 and fill or 0)
        B.rect(px, py, fill, fill, F.tint(col, a))
      end
    end
  end
end

-- Draw a stepped right-edge ossuary/catacomb CA frieze running vertically in the outer margin.
-- Safely confined to [W - x_inset - depth * pitch, W - x_inset].
local function draw_right_frieze(B, W, H, opt)
  local pitch = opt.pitch or 0.145
  local depth = opt.depth or 6
  local x_right = W - (opt.x_inset or 0.42)
  local y_bot = opt.y_bot or 2.4
  local y_top = opt.y_top or (H - 2.3)
  local rows = floor((y_top - y_bot) / pitch)
  if rows < 12 then return end

  local rng = ink.rng(opt.seed)
  local rules = { 105, 90, 150, 73 }
  local rule = rules[(opt.seed % #rules) + 1]

  -- Build architectural stepped bays: 3 or 4 active vertical bands with quiet gaps.
  local n_bays = opt.bays or 4
  local bay_mask = {}
  for k = 1, rows do bay_mask[k] = false end
  for b = 1, n_bays do
    local center = floor((b - 0.5) / n_bays * rows + rng.sym(rows * 0.04))
    local half_len = floor((rows / n_bays) * rng.range(0.24, 0.34))
    for k = max(2, center - half_len), min(rows - 1, center + half_len) do
      bay_mask[k] = true
    end
  end

  local first = {}
  for k = 1, rows do
    first[k] = (bay_mask[k] and rng.chance(0.24)) and 1 or 0
  end
  -- Ensure at least a few crisp anchor seeds per bay.
  for b = 1, n_bays do
    local c = max(3, min(rows - 2, floor((b - 0.5) / n_bays * rows)))
    first[c] = 1
  end

  local g = A.evolve(rule, rows, depth, first, {
    gate = function(k, r)
      if not bay_mask[k] then return false end
      -- Taper inward depth cleanly near bay boundaries for stepped catacomb profile.
      local near_edge = (not bay_mask[max(1, k - r)]) or (not bay_mask[min(rows, k + r)])
      return not near_edge
    end,
  })

  local fill = pitch * 0.78
  local max_alpha = opt.alpha or 0.62

  for r = 1, depth do
    local dist = r - 1 -- 0 at outer right edge, increasing inward toward text
    local edge_fade = (1.0 - dist / (depth + 0.4)) ^ 0.85
    for k = 1, rows do
      if g[r][k] == 1 then
        -- Vertical gentle dissolve near page top and bottom.
        local t = (k - 1) / (rows - 1)
        local v_fade = min(F.step(0.0, 0.08, t), F.step(0.0, 0.08, 1.0 - t))
        local a = max_alpha * (0.25 + 0.75 * edge_fade) * (0.35 + 0.65 * v_fade)

        local px = x_right - (dist + 1) * pitch
        local py = y_bot + (k - 1) * pitch

        -- Match logo balance: ~79% black/grey architectural backbone + ~12% red + ~9% yellow.
        local roll = rng.u()
        local col
        if roll < 0.12 then
          col = PAL.red[((k + r) % 3) + 1]
          a = min(0.88, a * 1.20)
        elseif roll < 0.21 then
          col = PAL.yellow[((k + r) % 3) + 1]
          a = min(0.90, a * 1.25)
        elseif dist == 0 or roll < 0.48 then
          col = PAL.black[(k % 2) + 1]
        else
          col = PAL.grey[((k + r) % 3) + 1]
        end

        B.rect(px, py, fill, fill, F.tint(col, a))
      end
    end
  end
end

-- First-page background frame: right-edge ossuary frieze, understated left-corner
-- registration brackets, and a subtle lower-right 3-row plinth.
function M.draw_firstpage_frame(pw_sp, ph_sp)
  local W, H = pw_sp * SP_TO_CM, ph_sp * SP_TO_CM
  local h = ART.current_hash()
  local B = emit_batch()

  local s_right = SHA.hash32(h, 0x71000001)
  local s_tl    = SHA.hash32(h, 0x71000002)
  local s_bl    = SHA.hash32(h, 0x71000003)
  local s_plinth = SHA.hash32(h, 0x71000004)

  -- Right-edge stepped ossuary frieze (kept comfortably in the 28 mm right margin).
  draw_right_frieze(B, W, H, {
    seed = s_right,
    pitch = 0.145,
    depth = 6,
    x_inset = 0.42,
    y_bot = 2.3,
    y_top = H - 2.2,
    bays = 4,
    alpha = 0.66,
  })

  -- Top-left and bottom-left understated corner registration friezes.
  draw_corner_frieze(B, 0.55, H - 0.55, 1, -1, 12, 0.14, s_tl, 0.56)
  draw_corner_frieze(B, 0.55, 0.55,     1,  1, 12, 0.14, s_bl, 0.52)

  -- Subtle lower-right 3-row x 20-col micro-plinth (distinct from a full-width foot).
  do
    local rng = ink.rng(s_plinth)
    local cols, rows, pitch = 20, 3, 0.14
    local first = {}
    for i = 1, cols do first[i] = rng.chance(0.42) and 1 or 0 end
    first[cols] = 1
    local g = A.evolve(90, cols, rows, first)
    local x_end = W - 0.42
    local y0 = 0.55
    local fill = pitch * 0.78
    for r = 1, rows do
      for c = 1, cols do
        if g[r][c] == 1 then
          local t = (c - 1) / (cols - 1) -- 0 at left fade, 1 at right corner
          local a = 0.55 * (0.18 + 0.82 * t * t) * (1.0 - 0.22 * (r - 1))
          local col
          if c == cols and r == 1 then
            col = PAL.yellow[2]
          elseif r == 1 then
            col = (c % 4 == 0) and PAL.red[2] or PAL.black[2]
          else
            col = PAL.grey[(c % 3) + 1]
          end
          B.rect(x_end - (cols - c + 1) * pitch, y0 + (r - 1) * pitch, fill, fill, F.tint(col, a))
        end
      end
    end
  end

  B.flush(W, H)
end

-- Interior pages (page >= 2): serene outer-margin stepped frieze + micro-corner marks.
function M.draw_interior_page(page_num, pw_sp, ph_sp)
  local W, H = pw_sp * SP_TO_CM, ph_sp * SP_TO_CM
  local h = ART.current_hash()
  local B = emit_batch()

  local p = tonumber(page_num) or 2
  local s_right = SHA.hash32(h, (0x72000000 + p * 7919) & 0xffffffff)
  local s_tr    = SHA.hash32(h, (0x73000000 + p * 6131) & 0xffffffff)
  local s_bl    = SHA.hash32(h, (0x74000000 + p * 4999) & 0xffffffff)

  draw_right_frieze(B, W, H, {
    seed = s_right,
    pitch = 0.14,
    depth = 5,
    x_inset = 0.44,
    y_bot = 2.5,
    y_top = H - 2.4,
    bays = 3,
    alpha = 0.46,
  })

  -- Crisp tiny registration ticks at top-right and bottom-left corners.
  draw_corner_frieze(B, W - 0.52, H - 0.52, -1, -1, 6, 0.13, s_tr, 0.36)
  draw_corner_frieze(B, 0.52,     0.52,      1,  1, 6, 0.13, s_bl, 0.34)

  B.flush(W, H)
end

-- Unified Corner-Brackets (Open Center) CA left margin for every math box
-- environment (theorem, proposition, lemma, corollary, definition, assumption,
-- conjecture, leanbox). Ignores _kind so all box kinds share one calm pattern
-- seeded deterministically per box from the manuscript SHA-256 digest.
function M.draw_box_bar(width_sp, height_sp, _kind, seq_num)
  local W = width_sp * SP_TO_CM
  local H = height_sp * SP_TO_CM
  if W <= 0.02 or H <= 0.05 then return end

  local h = ART.current_hash()
  local seed = SHA.hash32(h, (0x86000000 + (tonumber(seq_num) or 1) * 2654435761) & 0xffffffff)
  local rng = ink.rng(seed)
  local B = emit_batch()

  -- Continuous subtle 0.5pt neutral-grey left hairline across the open center.
  B.rect(0.012, 0, 0.018, H, PAL.rule_grey)

  local cols = 3
  local pitch = W / cols
  local rows = max(5, floor(H / pitch))
  local y_off = (H - rows * pitch) * 0.5
  local fill = pitch * 0.80
  local pad = (pitch - fill) * 0.5
  -- Guarantee at least 2 open rows in the center even on 1-line boxes.
  local cap = min(5, max(2, floor((rows - 2) / 2)))

  local top_c2 = rng.chance(0.75) and 1 or 0
  local top_c3 = (top_c2 == 0) and 1 or (rng.chance(0.45) and 1 or 0)
  local bot_c2 = rng.chance(0.65) and 1 or 0
  local bot_c3 = (bot_c2 == 0) and 1 or (rng.chance(0.55) and 1 or 0)

  local g_top = A.evolve(105, cols, cap, { 1, top_c2, top_c3 })
  local g_bot = A.evolve(105, cols, cap, { 1, bot_c2, bot_c3 })

  local grey_ramp = { PAL.black[1], PAL.black[2], PAL.grey[1], PAL.grey[2], PAL.grey[3] }

  for r = 1, cap do
    local max_col = cols - floor((r - 1) / 2)
    for c = 1, max_col do
      if (r == 1 and c == 1) or g_top[r][c] == 1 then
        local col = (r == 1 and c == 1) and PAL.red[2]
          or grey_ramp[min(5, c + ((r + (seed & 1)) % 2))]
        B.rect((c - 1) * pitch + pad, y_off + (rows - r) * pitch + pad, fill, fill, col)
      end
      if (r == 1 and c == 1) or g_bot[r][c] == 1 then
        local col = (r == 1 and c == 1) and PAL.yellow[2]
          or grey_ramp[min(5, c + ((r + ((seed >> 1) & 1)) % 2))]
        B.rect((c - 1) * pitch + pad, y_off + (r - 1) * pitch + pad, fill, fill, col)
      end
    end
  end

  B.flush(W, H)
end

return M
