-- deadmath_sha256.lua: pure Lua 5.3+ SHA-256 and deterministic seed derivation.
-- Computes FIPS 180-4 SHA-256 digests directly over strings or .tex files.
-- Round constants and initial hash words are derived at load time from the
-- fractional parts of the square roots and cube roots of the first 64 primes.

local M = {}

local band, bor, bxor = function(a, b) return a & b end, function(a, b) return a | b end, function(a, b) return a ~ b end
local floor, format = math.floor, string.format
local U32 = 0xffffffff

local function rotr(x, n)
  return ((x >> n) | ((x << (32 - n)) & U32)) & U32
end

-- Generate the first n primes.
local function first_primes(n)
  local primes, cand = {}, 2
  while #primes < n do
    local is_p = true
    local j = 1
    while j <= #primes and primes[j] * primes[j] <= cand do
      if cand % primes[j] == 0 then
        is_p = false
        break
      end
      j = j + 1
    end
    if is_p then primes[#primes + 1] = cand end
    cand = cand + 1
  end
  return primes
end

local PRIMES = first_primes(64)
local H_INIT = {}
local K_ROUND = {}

for i = 1, 8 do
  local r = PRIMES[i] ^ (1 / 2)
  H_INIT[i] = floor((r - floor(r)) * 4294967296) & U32
end
for i = 1, 64 do
  local r = PRIMES[i] ^ (1 / 3)
  K_ROUND[i] = floor((r - floor(r)) * 4294967296) & U32
end

-- Return lowercase 64-character SHA-256 hex digest of byte string msg.
function M.hash_string(msg)
  local len = #msg
  local bit_len_hi = floor(len / 536870912) & U32
  local bit_len_lo = (len * 8) & U32
  local pad_len = (55 - (len % 64)) % 64
  local padded = msg
    .. "\128"
    .. string.rep("\0", pad_len)
    .. string.pack(">I4I4", bit_len_hi, bit_len_lo)

  local h1, h2, h3, h4 = H_INIT[1], H_INIT[2], H_INIT[3], H_INIT[4]
  local h5, h6, h7, h8 = H_INIT[5], H_INIT[6], H_INIT[7], H_INIT[8]
  local w = {}

  for off = 1, #padded, 64 do
    for i = 1, 16 do
      local pos = off + (i - 1) * 4
      local b1, b2, b3, b4 = padded:byte(pos, pos + 3)
      w[i] = ((b1 << 24) | (b2 << 16) | (b3 << 8) | b4) & U32
    end
    for i = 17, 64 do
      local w15, w2 = w[i - 15], w[i - 2]
      local s0 = rotr(w15, 7) ~ rotr(w15, 18) ~ (w15 >> 3)
      local s1 = rotr(w2, 17) ~ rotr(w2, 19) ~ (w2 >> 10)
      w[i] = (w[i - 16] + s0 + w[i - 7] + s1) & U32
    end

    local a, b, c, d, e, f, g, h = h1, h2, h3, h4, h5, h6, h7, h8
    for i = 1, 64 do
      local S1 = rotr(e, 6) ~ rotr(e, 11) ~ rotr(e, 25)
      local ch = (e & f) ~ ((~e & U32) & g)
      local temp1 = (h + S1 + ch + K_ROUND[i] + w[i]) & U32
      local S0 = rotr(a, 2) ~ rotr(a, 13) ~ rotr(a, 22)
      local maj = (a & b) ~ (a & c) ~ (b & c)
      local temp2 = (S0 + maj) & U32

      h = g
      g = f
      f = e
      e = (d + temp1) & U32
      d = c
      c = b
      b = a
      a = (temp1 + temp2) & U32
    end

    h1 = (h1 + a) & U32
    h2 = (h2 + b) & U32
    h3 = (h3 + c) & U32
    h4 = (h4 + d) & U32
    h5 = (h5 + e) & U32
    h6 = (h6 + f) & U32
    h7 = (h7 + g) & U32
    h8 = (h8 + h) & U32
  end

  return format("%08x%08x%08x%08x%08x%08x%08x%08x", h1, h2, h3, h4, h5, h6, h7, h8)
end

-- Hash a file's raw bytes. Returns (hex, nil) or (nil, errmsg).
function M.hash_file(path)
  local fh, err = io.open(path, "rb")
  if not fh then return nil, err end
  local data = fh:read("*a")
  fh:close()
  if not data then return nil, "could not read " .. tostring(path) end
  return M.hash_string(data), nil
end

-- Resolve a 64-hex hash from an option string ("auto", empty, or explicit hex)
-- and an optional fallback file path (defaults to tex.jobname .. ".tex").
function M.resolve(hash_opt, source_path)
  if type(hash_opt) == "string" then
    local cleaned = hash_opt:gsub("%s+", ""):lower()
    if #cleaned == 64 and cleaned:match("^[0-9a-f]+$") then
      return cleaned, "explicit"
    end
  end
  local path = source_path
  if (not path or path == "") and tex and tex.jobname then
    path = tex.jobname .. ".tex"
  end
  if path and path ~= "" then
    local digest = M.hash_file(path)
    if digest then return digest, path end
    if kpse and kpse.find_file then
      local found = kpse.find_file(path, "tex")
      if found then
        local d2 = M.hash_file(found)
        if d2 then return d2, found end
      end
    end
  end
  return M.hash_string(tostring(path or "deadmath-default")), "fallback"
end

-- Deterministic 32-bit FNV-1a + Murmur3 finalizer over an ASCII string and salt.
function M.hash32(str, salt)
  local h = (0x811c9dc5 ~ (salt or 0)) & U32
  for i = 1, #str do
    h = ((h ~ str:byte(i)) * 0x01000193) & U32
  end
  h = ((h ~ (h >> 16)) * 0x85ebca6b) & U32
  h = ((h ~ (h >> 13)) * 0xc2b2ae35) & U32
  return (h ~ (h >> 16)) & U32
end

-- Format a digest in readable 8-char groups or abbreviated colophon form.
function M.grouped(hex)
  return hex:gsub("(%x%x%x%x%x%x%x%x)", "%1 "):gsub("%s+$", "")
end

function M.short(hex)
  if #hex < 16 then return hex end
  return hex:sub(1, 12) .. ".." .. hex:sub(-12)
end

-- Self-check against FIPS 180-4 vector for "abc".
function M.selftest()
  local got = M.hash_string("abc")
  local expect = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
  return got == expect, got, expect
end

return M
