-- sexy_frame.lua: shared furniture of the frame designs.
-- A frame design draws on the white page itself. Origin lower-left of the page,
-- y up, centimeters. No ground is painted and no filled panel is drawn: ink
-- is hairline, and a motif fades into the paper at its ends.

local ink = require("sexy_ink")
local hex, mix, ramp = ink.hex, ink.mix, ink.ramp
local min, max = math.min, math.max

local F = {}

F.paper = { 1, 1, 1 }
F.ink = hex("#1d2433")      -- slate, the text color of labels and rules
F.grey = hex("#7a8094")     -- secondary labels
F.pale = hex("#b8bccb")     -- construction lines
-- red to violet, saturated enough to stay legible as a hairline on white
F.spectrum = { hex("#e5383b"), hex("#f4811f"), hex("#f0b90d"), hex("#3dba58"), hex("#14b3c4"), hex("#2f6df0"), hex("#7a3fe0") }
-- the same ramp closed into a ring through magenta
F.cycle = { hex("#e5383b"), hex("#f4811f"), hex("#f0b90d"), hex("#3dba58"), hex("#14b3c4"), hex("#2f6df0"), hex("#7a3fe0"), hex("#cf3fa9"), hex("#e5383b") }

-- the mock cover of gallery/cover.tex, in cm from the top edge: the rule under
-- the company name, the rule under the title, the date line. The text column
-- runs from the design's inset plus 1.6 to 22 mm short of the right edge.
F.cover = { rule1 = 3.67, rule2 = 10.57, date = 25.3, right = 2.2, left_gap = 1.6 }

function F.rainbow(t) return ramp(F.spectrum, max(0, min(1, t))) end
function F.ring(t) return ramp(F.cycle, t % 1) end

-- a color a fraction a of the way from the paper to col: a = 1 is col, a = 0 is paper
function F.tint(col, a) return mix(F.paper, col, a) end

-- smoothstep from 0 at x <= a to 1 at x >= b
function F.step(a, b, x)
  local t = max(0, min(1, (x - a) / (b - a)))
  return t * t * (3 - 2 * t)
end

return F
