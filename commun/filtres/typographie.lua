-- Espaces insécables du français devant : ; ! ? et à l'intérieur des guillemets.
local NB, FINE = "\u{00A0}", "\u{202F}"
if FORMAT:match("latex") or FORMAT:match("beamer") then FINE = NB end
local avant = { [":"]=NB, [";"]=FINE, ["!"]=FINE, ["?"]=FINE, ["»"]=NB, ["%"]=NB }
function Inlines(l)
  for i = 2, #l - 1 do
    if l[i].t == "Space" or l[i].t == "SoftBreak" then
      local a, b = l[i-1], l[i+1]
      if b.t == "Str" then
        local c = utf8.char(utf8.codepoint(b.text, 1))
        if avant[c] and not b.text:match("^::") then l[i] = pandoc.Str(avant[c]) end
      end
      if a.t == "Str" and a.text:match("«$") then l[i] = pandoc.Str(NB) end
    end
  end
  return l
end
