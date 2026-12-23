-- ::: {.objectifs} : cadre des objectifs du chapitre.
function Div(d)
  if d.classes:includes("objectifs") and FORMAT:match("latex") then
    local c = pandoc.List({ pandoc.RawBlock("latex", "\\begin{tcolorbox}[enonce=laiton]") })
    c:extend(d.content); c:insert(pandoc.RawBlock("latex", "\\end{tcolorbox}"))
    return c
  end
end
