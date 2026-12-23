-- Dans les PDF, un lien vers une page .qmd du site devient une adresse complète.
local base = "https://kebhic.github.io/econometrics/"
function Link(l)
  if l.target:match("^https?:") or l.target:match("^#") then return nil end
  if l.target:match("^%d%d%-[%w-]+%.qmd$") then return l.content end   -- renvoi à un autre chapitre du livre
  local t = l.target:gsub("^%.%./%.%./", ""):gsub("%.qmd", ".html")
  if t:match("^%.%./") then t = t:gsub("^%.%./", "") elseif not t:match("/") then t = "gouvernance/" .. t end
  l.target = base .. t
  return l
end
