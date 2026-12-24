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
  -- Page web : deux blocs repliables. Le code est ouvert ; une sortie de plus de 15 lignes est repliée.
  local _, sauts = out:gsub("\n", ""); local n = sauts + 1
  local function repli(classe, ouvert, titre, bloc)
    return { pandoc.RawBlock("html", '<details class="repli"' .. (ouvert and " open" or "") .. '><summary class="' .. classe .. '">' .. titre .. "</summary>"), bloc, pandoc.RawBlock("html", "</details>") }
  end
  local blocs = repli("etiquette", true, L .. " : " .. d.attributes.script, entree)
  for _, b in ipairs(repli("etiquette etq-sortie", n <= 15, "Sortie " .. L .. (n > 15 and (" (" .. n .. " lignes)") or ""), sortie)) do table.insert(blocs, b) end
  return pandoc.Div(blocs, pandoc.Attr("", { "cadre-code" }))
end
