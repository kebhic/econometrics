-- PDF seulement. Un titre suivi directement d'un tableau change de page avec lui :
-- sans cela, longtable peut imprimer un en-tête orphelin avant le titre.
if not FORMAT:match("latex") then return {} end
return {{
  Pandoc = function(doc)
    local b, r = doc.blocks, pandoc.List()
    for i, x in ipairs(b) do
      if x.t == "Header" and b[i + 1] then
        local t = b[i + 1]
        if t.t == "Div" and t.content[1] then t = t.content[1] end
        if t.t == "Table" or x.identifier:match("%-synthese$") then
          r:insert(pandoc.RawBlock("latex", "\\needspace{19\\baselineskip}"))
        end
      end
      r:insert(x)
    end
    doc.blocks = r
    return doc
  end
}}
