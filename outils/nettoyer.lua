-- Après la compilation du site : nomme les menus pour les lecteurs d'écran, rend les tableaux défilables, et retire les appels à des serveurs tiers ajoutés par défaut avec MathJax.
-- Exécuté par Quarto lui-même ; aucun autre logiciel n'est nécessaire.
for f in (os.getenv("QUARTO_PROJECT_OUTPUT_FILES") or ""):gmatch("[^\r\n]+") do
  if f:match("%.html$") then
    local h = io.open(f, "rb")
    if h then
      local s = h:read("a"); h:close()
      local t = s:gsub('<script[^>]*polyfill%.min%.js[^>]*></script>', ''):gsub('<script[^>]*src="data:text/javascript,"[^>]*></script>', '')
      t = t:gsub('<nav class="navbar', '<nav aria-label="Menu principal" class="navbar'):gsub('<nav id="quarto%-sidebar"', '<nav aria-label="Menu de la section" id="quarto-sidebar"')
      t = t:gsub('<nav class="quarto%-page%-breadcrumbs', '<nav aria-label="Fil d\'Ariane" class="quarto-page-breadcrumbs')
      -- le lien d'évitement doit être le premier élément atteint au clavier
      local ev = t:match('<a class="evitement".-</a>')
      if ev then
        local a, b = t:find(ev, 1, true); t = t:sub(1, a - 1) .. t:sub(b + 1)
        local _, f = t:find('<body[^>]*>'); t = t:sub(1, f) .. "\n" .. ev .. t:sub(f + 1)
      end
      -- Quarto déplace le premier h1 hors de sa place : les pages composées le notent <titre-page>
      t = t:gsub('<titre%-page>', '<h1>'):gsub('</titre%-page>', '</h1>')
      -- le logo double le lien du titre : un seul lien suffit au clavier et au lecteur d'écran
      t = t:gsub('class="navbar%-brand navbar%-brand%-logo"', 'class="navbar-brand navbar-brand-logo" aria-hidden="true" tabindex="-1"')
      -- les titres repliables sont des boutons, pas des zones de navigation
      t = t:gsub('(<a[^>]-) role="navigation"', '%1 role="button" tabindex="0"')
      t = t:gsub('<table', '<div class="defile"><table'):gsub('</table>', '</table></div>')
      if t ~= s then h = assert(io.open(f, "wb")); h:write(t); h:close() end
    end
  end
end
