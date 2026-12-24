-- encadre « À refaire sans regarder » dans le PDF des fiches
function Div(d)
  if d.classes:includes('a-refaire') then
    d.content:insert(1, pandoc.RawBlock('latex', '\\begin{tcolorbox}[enonce=laiton]'))
    d.content:insert(pandoc.RawBlock('latex', '\\end{tcolorbox}'))
    return d.content
  end
end
