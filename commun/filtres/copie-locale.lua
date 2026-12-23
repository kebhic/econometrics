-- PDF : copie les figures (et les fichiers listés dans « copier: ») dans _figures/, à côté du document.
-- LaTeX n'a ainsi besoin de lire aucun dossier extérieur au sien.
if not FORMAT:match("latex") and not FORMAT:match("beamer") then return {} end
local function copier(src)
  local nom = src:match("([^/\\]+)$")
  local f = io.open(src, "rb")
  if not f then error("figure introuvable : " .. src) end
  local d = f:read("a"); f:close()
  pandoc.system.make_directory("_figures", true)
  local g = assert(io.open("_figures/" .. nom, "wb")); g:write(d); g:close()
  return "_figures/" .. nom
end
return {
  -- les sections ont les mêmes identifiants dans chaque chapitre : on les retire du livre
  { Header = function(h) if h.identifier:match("^sec%-") then h.identifier = ""; return h end end },
  { Meta = function(m)
      if m.copier then for _, s in ipairs(m.copier) do copier(pandoc.utils.stringify(s)) end end
    end },
  { Image = function(i)
      if not i.src:match("^https?:") then
        local s = i.src; if not s:match("%.%w+$") then s = s .. ".pdf" end
        i.src = copier(s); return i
      end
    end } }
