-- pandoc Lua filter: render <span style="color:green"> as green text in docx
function Span(el)
  local style = el.attributes['style'] or ''
  if style:match('color:%s*green') then
    local open = pandoc.RawInline('openxml', '<w:r><w:rPr><w:color w:val="00A000"/></w:rPr><w:t xml:space="preserve">')
    local close = pandoc.RawInline('openxml', '</w:t></w:r>')
    local out = {}
    -- keep inner inlines but colour plain text runs; simplest robust approach: colour via a character style
    return pandoc.Span(el.content, pandoc.Attr('', {}, {['custom-style']='GreenText'}))
  end
end
