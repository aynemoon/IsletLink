"""Render the editable report with relative figures and clickable references."""
from pathlib import Path
import markdown
from weasyprint import HTML
root=Path(__file__).resolve().parents[1]
src=root/"reports/IsletLink.md"
style="""@page{size:A4;margin:18mm 18mm 18mm;@bottom-left{content:'IsletLink  ·  Research report';font:8pt sans-serif;color:#596d72}@bottom-right{content:counter(page);font:8pt sans-serif;color:#596d72}}body{font:10.4pt/1.45 'DejaVu Sans',sans-serif;color:#223642}h1,h2,h3{font-family:'DejaVu Serif',serif;color:#124748;break-after:avoid}h1{font-size:23pt;line-height:1.16}h2{font-size:17pt}h3{font-size:12pt}img{max-width:100%;max-height:68mm}a{color:#006b70}table{border-collapse:collapse;width:100%;font-size:9pt;break-inside:avoid}th,td{text-align:left;padding:4pt;border-bottom:1px solid #d2dddd}th{background:#e5efee}p{orphans:3;widows:3}li{margin:4pt 0}"""
body=markdown.markdown(src.read_text(),extensions=["tables"])
HTML(string=f"<style>{style}</style>{body}",base_url=str(src.parent)+"/").write_pdf(src.with_suffix(".pdf"))
