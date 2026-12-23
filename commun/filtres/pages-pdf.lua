-- PDF seulement. Un titre suivi d'un tableau change de page avec lui :
-- sans cela, longtable peut imprimer un en-tête orphelin avant le titre.
if not FORMAT:match("latex") then return {} end
return {{
  Pandoc = function(doc)
    local b, r = doc.blocks, pandoc.List()
    for i, x in ipairs(b) do
      if x.t == "Header" and b[i + 1] and not (i > 1 and b[i - 1].t == "Header") then
        -- on saute les sous-titres et les commandes LaTeX pour trouver ce qui suit vraiment
        local j = i + 1
        while b[j + 1] and (b[j].t == "Header" or b[j].t == "RawBlock") do j = j + 1 end
        local t = b[j]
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
