-- Espaces insécables du français devant : ; ! ? et à l'intérieur des guillemets, et dans les nombres.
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
      -- séparateur des milliers : « 15 992 » ne se coupe jamais en fin de ligne ; une année suivie d'un nombre n'est pas touchée
      if a.t == "Str" and b.t == "Str" and l[i].t ~= "Str" and (a.text:match("^%d%d?%d?$") or a.text:match("[^%d,]%d%d?%d?$"))
        and (b.text:match("^%d%d%d$") or b.text:match("^%d%d%d%D")) then l[i] = pandoc.Str(NB) end
    end
  end
  if FORMAT:match("html") then   -- une formule et la ponctuation qui la suit restent sur la même ligne
    local r, i = pandoc.Inlines{}, 1
    while i <= #l do
      local bloc = 0
      if l[i].t == "Math" and l[i].mathtype == "InlineMath" then
        local b, c = l[i+1], l[i+2]
        if b and b.t == "Str" and b.text:match("^[%.,;:%)]") then bloc = 1
        elseif b and c and b.t == "Str" and c.t == "Str" and (b.text == NB or b.text == FINE) and c.text:match("^[;:!%?%%]") then bloc = 2 end
      end
      if bloc > 0 then
        local g = pandoc.Inlines{}
        for k = 0, bloc do g:insert(l[i+k]) end
        r:insert(pandoc.Span(g, pandoc.Attr("", {"insecable"})))
      else r:insert(l[i]) end
      i = i + bloc + 1
    end
    return r
  end
  return l
end
