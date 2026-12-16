-- sexy_hilbert.lua: Hilbert curves for the frame designs.

local H = {}
local abs = math.abs

local function sign(v) return v > 0 and 1 or (v < 0 and -1 or 0) end

-- gilbert2d: a generalized Hilbert curve through every cell of a w by h
-- rectangle, one continuous path. Appends { x, y } cells to out. Call as
-- H.gilbert(out, 0, 0, w, 0, 0, h) for the rectangle with axes a = (w, 0), b = (0, h).
function H.gilbert(out, x, y, ax, ay, bx, by)
  local w, h = abs(ax + ay), abs(bx + by)
  local dax, day, dbx, dby = sign(ax), sign(ay), sign(bx), sign(by)
  if h == 1 then
    for _ = 1, w do out[#out + 1] = { x, y } x, y = x + dax, y + day end
    return
  end
  if w == 1 then
    for _ = 1, h do out[#out + 1] = { x, y } x, y = x + dbx, y + dby end
    return
  end
  local ax2, ay2, bx2, by2 = ax // 2, ay // 2, bx // 2, by // 2
  local w2, h2 = abs(ax2 + ay2), abs(bx2 + by2)
  if 2 * w > 3 * h then
    if w2 % 2 ~= 0 and w > 2 then ax2, ay2 = ax2 + dax, ay2 + day end
    H.gilbert(out, x, y, ax2, ay2, bx, by)
    H.gilbert(out, x + ax2, y + ay2, ax - ax2, ay - ay2, bx, by)
  else
    if h2 % 2 ~= 0 and h > 2 then bx2, by2 = bx2 + dbx, by2 + dby end
    H.gilbert(out, x, y, bx2, by2, ax2, ay2)
    H.gilbert(out, x + bx2, y + by2, ax, ay, bx - bx2, by - by2)
    H.gilbert(out, x + (ax - dax) + (bx2 - dbx), y + (ay - day) + (by2 - dby), -bx2, -by2, -(ax - ax2), -(ay - ay2))
  end
end

-- the d-th cell of the Hilbert curve on an n by n grid, n a power of two
function H.d2xy(n, d)
  local x, y, t, s = 0, 0, d, 1
  while s < n do
    local rx = 1 & (t // 2)
    local ry = 1 & (t ~ rx)
    if ry == 0 then
      if rx == 1 then x, y = s - 1 - x, s - 1 - y end
      x, y = y, x
    end
    x, y = x + s * rx, y + s * ry
    t, s = t // 4, s * 2
  end
  return x, y
end

return H
