-- Après la compilation du site : retire les appels à des serveurs tiers ajoutés par défaut avec MathJax.
-- Exécuté par Quarto lui-même ; aucun autre logiciel n'est nécessaire.
for f in (os.getenv("QUARTO_PROJECT_OUTPUT_FILES") or ""):gmatch("[^\r\n]+") do
  if f:match("%.html$") then
    local h = io.open(f, "rb")
    if h then
      local s = h:read("a"); h:close()
      local t = s:gsub('<script[^>]*polyfill%.min%.js[^>]*></script>', ''):gsub('<script[^>]*src="data:text/javascript,"[^>]*></script>', '')
      if t ~= s then h = assert(io.open(f, "wb")); h:write(t); h:close() end
    end
  end
end
