-- ::: {.code-verifie langue="R" script="mco.R" sortie="mco.R.txt" titre="..."} :::
-- Affiche le script puis sa sortie enregistrée, dans deux cadres distincts.
-- Le document ne calcule rien : les sorties viennent de outils/executer_codes.py.
local classes = { R = "r", Python = "python", Julia = "julia" }
local function lire(p)
  local f = io.open(p, "r")
  if not f then error("fichier introuvable : " .. p) end
  local s = f:read("a"); f:close()
  return (s:gsub("\r\n", "\n"):gsub("%s+$", ""))
end
-- Le volume se lit dans le chemin du document : manuels/d-dia/... ou lecture/d-dia/...
local function dossier_code()
  local pistes = { (quarto and quarto.doc and quarto.doc.input_file) or "", pandoc.system.get_working_directory() }
  for _, p in ipairs(pistes) do
    p = p:gsub("\\", "/")
    local v = p:match("/manuels/([%w%-]+)") or p:match("/lecture/([%w%-]+)")
    if v then return "../../manuels/" .. v .. "/code/" end
  end
  error("code-verifie : volume introuvable ; indiquez l'attribut dossier=\"...\"")
end
function Div(d)
  if not d.classes:includes("code-verifie") then return nil end
  local L, base = d.attributes.langue, d.attributes.dossier or dossier_code()
  local src, out = lire(base .. d.attributes.script), lire(base .. "sorties/" .. d.attributes.script .. ".txt")
  local entree = pandoc.CodeBlock(src, pandoc.Attr("", { classes[L] }))
  local sortie = pandoc.CodeBlock(out, pandoc.Attr("", { "sortie" }))
  if FORMAT:match("latex") then
    return { pandoc.RawBlock("latex", "\\begin{cadreentree}{" .. L .. " : " .. d.attributes.script:gsub("_", "\\_") .. "}"), entree,
      pandoc.RawBlock("latex", "\\end{cadreentree}\\begin{cadresortie}{Sortie " .. L .. "}"),
      pandoc.CodeBlock(out), pandoc.RawBlock("latex", "\\end{cadresortie}") }
  end
  return pandoc.Div({
    pandoc.Div({ pandoc.Plain({ pandoc.Str(L .. " : " .. d.attributes.script) }) }, pandoc.Attr("", { "etiquette" })), entree,
    pandoc.Div({ pandoc.Plain({ pandoc.Str("Sortie " .. L) }) }, pandoc.Attr("", { "etiquette", "etq-sortie" })), sortie },
    pandoc.Attr("", { "cadre-code" }))
end
