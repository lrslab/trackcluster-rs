#!/usr/bin/env python3
"""Build the TrackCluster-RS methods schematic as editable SVG and vector PDF.

Requires reportlab. PNG exports are rendered from the PDF with Poppler.
All depicted tracks, matrices and call states are schematic, not measured data.
"""
from pathlib import Path
from html import escape
import json
import math

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/figures"
PDF_OUT = ROOT / "output/pdf"
OUT.mkdir(parents=True, exist_ok=True)
PDF_OUT.mkdir(parents=True, exist_ok=True)

W, H = 1260, 1700
SCALE = (183 / 25.4 * 72) / W
FONT_DIR = Path("/System/Library/Fonts/Supplemental")
for name, filename in [("Arial", "Arial.ttf"), ("Arial-Bold", "Arial Bold.ttf")]:
    pdfmetrics.registerFont(TTFont(name, str(FONT_DIR / filename)))

C = {
    "ink": "#202C34", "muted": "#59656D", "rule": "#D9E0E3",
    "gray": "#94A0A6", "pale": "#E3E9EC", "faint": "#F6F8F9",
    "blue": "#387BA6", "blue_light": "#C7DAE7", "blue_pale": "#F0F5F9",
    "teal": "#168777", "teal_light": "#CAE3DC", "teal_pale": "#EFF7F4",
    "orange": "#C58628", "orange_light": "#F0DFBF", "orange_pale": "#FBF6EB",
    "purple": "#82659C", "purple_light": "#E8DFF0", "purple_pale": "#F6F2F8",
    "white": "#FFFFFF",
}
PDF = PDF_OUT / "trackcluster_rs_fig1.pdf"
cv = canvas.Canvas(str(PDF), pagesize=(W * SCALE, H * SCALE), pageCompression=1)
cv.setTitle("TrackCluster-RS: isoform discovery, quantification and RNA modification analysis")
cv.setAuthor("TrackCluster-RS")
cv.setSubject("Original methods schematic; illustrative tracks and values, no benchmark claims")
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{H/W*183:.3f}mm" viewBox="0 0 {W} {H}">',
       '<title>TrackCluster-RS workflow and core analysis modules</title>',
       '<desc>Six panels show the workflow, an expanded splice-junction correction mechanism, terminal-aware clustering, structural classification, multi-sample quantification, and optional isoform-resolved RNA modification analysis. All tracks and values are schematic.</desc>']
audit_text = []
YOFF = 0


def color(c):
    return C.get(c, c)


def pcolor(c):
    return HexColor(color(c))


def line(x1, y1, x2, y2, c="ink", sw=1.6, dash=None):
    d = f' stroke-dasharray="{dash[0]} {dash[1]}"' if dash else ""
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color(c)}" stroke-width="{sw}"{d}/>')
    cv.setStrokeColor(pcolor(c)); cv.setLineWidth(sw*SCALE)
    cv.setDash([v*SCALE for v in dash] if dash else [])
    cv.line(x1*SCALE,(H-y1)*SCALE,x2*SCALE,(H-y2)*SCALE)
    cv.setDash([])


def rect(x, y, w, h, fill="white", stroke=None, sw=1.0, radius=0):
    svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{color(fill) if fill else "none"}" stroke="{color(stroke) if stroke else "none"}" stroke-width="{sw}"/>')
    if fill: cv.setFillColor(pcolor(fill))
    if stroke: cv.setStrokeColor(pcolor(stroke))
    cv.setLineWidth(sw*SCALE)
    args=(x*SCALE,(H-y-h)*SCALE,w*SCALE,h*SCALE)
    if radius: cv.roundRect(*args,radius*SCALE,stroke=bool(stroke),fill=bool(fill))
    else: cv.rect(*args,stroke=bool(stroke),fill=bool(fill))


def circle(x, y, r, fill="white", stroke=None, sw=1.3):
    svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color(fill) if fill else "none"}" stroke="{color(stroke) if stroke else "none"}" stroke-width="{sw}"/>')
    if fill: cv.setFillColor(pcolor(fill))
    if stroke: cv.setStrokeColor(pcolor(stroke))
    cv.setLineWidth(sw*SCALE)
    cv.circle(x*SCALE,(H-y)*SCALE,r*SCALE,stroke=bool(stroke),fill=bool(fill))


def poly(points, fill="ink", stroke=None, sw=1.3):
    points_s=" ".join(f"{x},{y}" for x,y in points)
    svg.append(f'<polygon points="{points_s}" fill="{color(fill) if fill else "none"}" stroke="{color(stroke) if stroke else "none"}" stroke-width="{sw}"/>')
    p=cv.beginPath();p.moveTo(points[0][0]*SCALE,(H-points[0][1])*SCALE)
    for x,y in points[1:]: p.lineTo(x*SCALE,(H-y)*SCALE)
    p.close()
    if fill: cv.setFillColor(pcolor(fill))
    if stroke: cv.setStrokeColor(pcolor(stroke))
    cv.setLineWidth(sw*SCALE);cv.drawPath(p,stroke=bool(stroke),fill=bool(fill))


def text(x, y, value, size=19, c="ink", bold=False, anchor="start"):
    font="Arial-Bold" if bold else "Arial"
    width=pdfmetrics.stringWidth(value,font,size)
    left=x if anchor=="start" else x-width/2 if anchor=="middle" else x-width
    audit_text.append({"text":value,"x":round(left,2),"y":y+YOFF,"width":round(width,2),"font_px":size})
    svg.append(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{anchor}" fill="{color(c)}">{escape(value)}</text>')
    cv.setFont(font,size*SCALE);cv.setFillColor(pcolor(c))
    cv.drawString(left*SCALE,(H-y)*SCALE,value)


def lines(x,y,values,size=19,c="ink",bold=False,leading=25,anchor="start"):
    for i,s in enumerate(values):text(x,y+i*leading,s,size,c,bold,anchor)


def arrow(x1,y1,x2,y2,c="muted",sw=1.9,head=7,dash=None):
    line(x1,y1,x2,y2,c,sw,dash)
    a=math.atan2(y2-y1,x2-x1)
    pts=[(x2,y2),(x2-head*math.cos(a)+head*.46*math.sin(a),y2-head*math.sin(a)-head*.46*math.cos(a)),(x2-head*math.cos(a)-head*.46*math.sin(a),y2-head*math.sin(a)+head*.46*math.cos(a))]
    poly(pts,c)


def track(x,y,w,exons,c="gray",height=9,introns=None,sl=False,end=False):
    """Transcript-order plus-strand cartoon with exon intervals on [0,1]."""
    introns=introns or c
    for (_,b),(a,_) in zip(exons,exons[1:]):
        line(x+b*w,y,x+a*w,y,introns,1.5)
        if (a-b)*w>32:
            mid=x+(a+b)/2*w
            line(mid-3,y-3,mid+1,y,introns,1.1)
            line(mid+1,y,mid-3,y+3,introns,1.1)
    for a,b in exons:rect(x+a*w,y-height/2,(b-a)*w,height,c)
    if sl:rect(x+exons[0][0]*w-5,y-height/2-3,5,height+6,"orange")
    if end:circle(x+exons[-1][1]*w,y,4.5,"orange")


def panel(letter,title,x,y,w):
    text(x,y,letter,29,bold=True)
    text(x+31,y-1,title,23,bold=True)
    line(x,y+16,x+w,y+16,"rule",1.2)


def number(x,y,n):
    circle(x,y-6,12,"blue_pale")
    text(x,y,str(n),17,"blue",True,"middle")


def legend_sw(x,y,c,label):
    rect(x,y-9,15,9,c)
    text(x+22,y,label,17,"muted")


E=[(0,.22),(.40,.56),(.75,1)]
SKIP=[(0,.22),(.75,1)]
SHORT5=[(.13,.22),(.40,.56),(.75,1)]
SHORT3=[(0,.22),(.40,.56),(.75,.88)]

# Header: restrained and legible at a two-column journal width.
rect(0,0,W,H,"white")
text(32,43,"TrackCluster-RS",32,bold=True)
text(32,77,"Isoform discovery, quantification and RNA modification analysis",23,"muted")
line(32,97,1228,97,"rule",1.4)

# a | Workflow.
panel("a","From long reads to an isoform-resolved transcriptome",32,133,1196)
for x,heading in [(52,"Long-read inputs"),(351,"Pool & cluster by gene"),(678,"Shared isoform catalog"),(1000,"Biological outputs")]:
    text(x,181,heading,21,bold=True)
text(52,208,"Aligned reads (BAM / BED)",18,"muted")
for i,(exons,cc) in enumerate([(E,"gray"),(SHORT5,"gray"),(SKIP,"gray"),(E,"gray")]):
    track(83,236+20*i,181,exons,cc,8)
text(52,250,"S1",16,"muted")
text(52,290,"S2",16,"muted")
text(52,324,"One or multiple samples",18,"muted")
track(83,355,181,E,"ink",9)
text(52,386,"Reference: GTF / GFF3 / BED",18,"muted")
arrow(286,263,325,263)

for x,label in [(356,"Gene 1"),(499,"Gene 2")]:
    text(x+54,218,label,18,"muted",False,"middle")
    rect(x,230,110,78,"faint",None,radius=4)
    for i,exons in enumerate([E,SHORT5,SKIP]):track(x+12,246+i*22,86,exons,"gray",7)
text(351,338,"Correct junctions → cluster chains",18,"blue",True)
text(351,363,"Default mode; parallel in Rust",18,"muted")
text(351,388,"Alternative: exon / intron overlap",18,"muted")
arrow(622,263,657,263)

for i,(exons,cc) in enumerate([(E,"teal"),(SKIP,"blue"),(SHORT3,"orange")]):
    text(678,236+i*30,f"I{i+1}",17,cc,True)
    track(711,230+i*30,204,exons,cc,11)
text(678,323,"Known + novel structures",18,"muted")
arrow(798,335,798,351,"muted",1.6,6)
rect(675,359,247,37,"teal_pale",None,radius=4)
text(798.5,383,"Unique read-to-isoform map",17,"teal",True,"middle")

arrow(938,230,986,230,"muted",1.6,6)
line(922,377,951,377,"teal",1.6)
line(951,296,951,377,"teal",1.6)
for yy in [296,366]:arrow(951,yy,986,yy,"teal",1.6,6)
track(1001,228,75,E,"blue",7)
text(1090,233,"Structures",19)
for i,h in enumerate([15,24,11]):rect(1003+17*i,306-h,10,h,"teal")
lines(1070,291,["Counts &","isoform usage"],19,leading=23)
for i,cc in enumerate(["purple","white","purple"]):circle(1007+20*i,365,6,cc,"purple",1.4)
lines(1080,360,["RNA","modifications*"],19,leading=23)

# b | Splice-junction correction receives a complete, full-width mechanism panel.
panel("b","Splice-junction correction in junction mode",32,454,1196)
for x,n,labels in [(53,1,["Collect locus-wide", "splice-site evidence"]),
                   (444,2,["Resolve sites by support", "and correction distance"]),
                   (889,3,["Rebuild and validate", "corrected read tracks"])]:
    number(x+11,498,n)
    lines(x+32,494,labels,19,bold=True,leading=23)

# Input tracks introduce coordinate jitter; bars below summarize a locus, not
# just the three illustrative rows. Supported non-reference sites remain valid.
for xx in [84+.22*272,84+.40*272,84+.56*272,84+.75*272]:
    line(xx,540,xx,614,"rule",1.1,(3,3))
track(84,550,272,E,"ink",8)
track(84,577,272,[(0,.24),(.42,.56),(.75,1)],"gray",8)
track(84,604,272,[(.06,.21),(.40,.56),(.75,1)],"gray",8)
legend_sw(84,637,"ink","Reference")
legend_sw(239,637,"gray","Reads")
text(53,658,"Weighted site support (illustrative)",17,"muted")
line(86,748,377,748,"muted",1.2)
line(86,708,377,708,"gray",1.1,(4,3))
text(75,713,"k",17,"muted",False,"end")
for x,score,cc in [(126,8,"blue"),(160,2,"orange"),(264,6,"teal"),(346,1,"orange")]:
    rect(x-6,748-score*8,12,score*8,cc)
    text(x,748-score*8-8,str(score),16,cc,True,"middle")
text(231,774,"Genomic splice-site position",17,"muted",False,"middle")
text(53,808,"Site weights: read = 1; reference = 5",18,"muted")
arrow(394,650,424,650,"muted",1.7,6)

# Three explicit decisions. The diagram never implies nearest-target or
# strongest-target selection; the implementation uses eligible flanking sites.
text(450,553,"Low support; eligible anchor within δ",18,"ink",True)
line(466,592,611,592,"rule",1.2)
rect(484,578,8,14,"orange")
rect(584,555,8,37,"blue")
arrow(501,572,574,572,"blue",1.8,6)
text(642,583,"Correct position",18,"blue",True)

text(450,636,"High support, including non-reference sites",18,"ink",True)
line(466,678,611,678,"rule",1.2)
rect(484,641,8,37,"teal")
arrow(507,659,574,659,"teal",1.8,6)
rect(584,641,8,37,"teal")
text(642,669,"Retain position",18,"teal",True)

text(450,720,"Low support; no eligible correction target",18,"ink",True)
line(466,760,611,760,"rule",1.2)
rect(484,746,8,14,"orange")
arrow(507,751,574,751,"gray",1.5,6)
line(582,744,596,758,"gray",1.5)
line(582,758,596,744,"gray",1.5)
text(642,756,"Read → unused",18,"muted")
text(450,808,"Defaults: k = 5; δ = 10 bp (configurable)",18,"muted")
arrow(845,650,874,650,"muted",1.7,6)

text(894,551,"Reference remains unchanged",17,"muted")
track(905,573,288,E,"ink",8)
text(894,609,"Corrected reads",17,"muted")
track(905,630,288,E,"blue",9)
track(905,654,288,[(.06,.22),(.40,.56),(.75,1)],"blue",9)
track(905,678,288,[(0,.22),(.46,.56),(.75,1)],"teal",9)
text(894,713,"Validate exon geometry",18,bold=True)
lines(894,739,["Distinct, ordered internal boundaries",
                "Positive exons within the read span"],16.5,"muted",leading=23)
text(894,787,"Invalid reconstruction → unused",17,"muted")
text(894,811,"Then cluster corrected chains",18,"blue",True)

# c | Chain clustering and independent terminal evidence follow correction.
panel("c","Cluster corrected chains with terminal evidence",32,852,742)
for x,labels in [(53,["Collapse compatible","5′ fragments"]),
                 (306,["Retain supported","5′ starts"]),
                 (559,["Retain supported","3′ ends"])]:
    lines(x,901,labels,19,bold=True,leading=23)
track(53,958,193,E,"teal",10)
track(53,983,193,SHORT5,"teal_light",8)
track(53,1008,193,[(.43,.56),(.75,1)],"teal_light",8)
arrow(149,1030,149,1049,"teal",1.6,6)
track(53,1070,193,E,"teal",11)
lines(53,1110,["Compatible reads merge;","membership is retained."],17,"muted",leading=23)

track(307,952,193,E,"gray",7)
for yy in [980,1004]:track(307,yy,193,SHORT5,"blue_light",8,sl=True)
line(332.1,940,332.1,1083,"orange",1.1,(3,3))
arrow(403,1030,403,1049,"blue",1.6,6)
track(307,1070,193,SHORT5,"blue",11,sl=True)
lines(307,1110,["Optional SL evidence;","off by default."],17,"muted",leading=23)

track(560,952,192,E,"gray",7)
for yy in [980,1004]:track(560,yy,192,SHORT3,"orange_light",8,end=True)
line(729,940,729,1083,"orange",1.1,(3,3))
arrow(656,1030,656,1049,"orange",1.6,6)
track(560,1070,192,SHORT3,"orange",11,end=True)
lines(560,1110,["Same-chain 3′ support;","endpoints are retained."],17,"muted",leading=23)
text(53,1176,"Terminal support is determined before batching.",18,"muted")
text(53,1207,"Alternative mode: two-pass exon / intron overlap clustering",18,"muted")

# d | Legacy structural interpretation, redrawn as compact paired cartoons.
panel("d","Interpret transcript structures",812,852,416)
legend_sw(814,892,"ink","Reference")
legend_sw(963,892,"blue","Query isoform")
examples=[
    ("Terminal exon gain / loss",E,[(0,.22),(.40,.56)]),
    ("UTR extension / truncation",E,[(.08,.22),(.40,.56),(.75,.88)]),
    ("Exon inclusion / skipping",E,SKIP),
    ("Intron retention",E,[(0,.56),(.75,1)]),
    ("Alternative splice site",E,[(0,.22),(.46,.56),(.75,1)]),
]
for i,(label,ref,query) in enumerate(examples):
    y=919+i*54
    text(814,y,label,18.5,bold=False)
    track(838,y+14,336,ref,"ink",6)
    track(838,y+31,336,query,"blue",7)
text(814,1189,"Gene fusion",18.5)
track(838,1204,146,[(0,.35),(.64,1)],"ink",6)
track(1030,1204,144,[(0,.4),(.68,1)],"ink",6)
track(838,1221,336,[(0,.152),(.278,.435),(.571,.743),(.863,1)],"blue",7)
text(814,1244,"11 event labels + annotated reference",17,"muted")

# e/f | Existing quantitative outputs move down, preserving their local layout.
YOFF = 275
svg.append(f'<g transform="translate(0,{YOFF})">')
cv.saveState();cv.translate(0,-YOFF*SCALE)

# e | Shared-catalog per-sample quantification (schematic matrix, no real data).
panel("e","Quantify across samples",32,1007,535)
text(52,1047,"One shared catalog, separate sample counts",19)
for i,(exons,cc) in enumerate([(E,"teal"),(SKIP,"blue"),(SHORT3,"orange")]):
    y=1146+i*48
    text(53,y+5,f"I{i+1}",18,cc,True)
    track(86,y,166,exons,cc,11)
arrow(270,1194,296,1194,"muted",1.6,6)
for i,label in enumerate(["A1","A2","B1","B2"]):text(329+i*49,1113,label,18,"muted",False,"middle")
for x1,x2,lab in [(309,399,"Condition A"),(407,497,"Condition B")]:
    line(x1,1091,x2,1091,"gray",2.2)
    text((x1+x2)/2,1081,lab,16,"muted",False,"middle")
shades=[['#5A9D91','#438F83','#CDE4DE','#BBDAD2'],['#BCD4E4','#CCDFEC','#477FA6','#387BA6'],['#F3E8D3','#EEDBB9','#DEC18C','#E8D1AA']]
for i in range(3):
    for j in range(4):rect(307+j*49,1126+i*48,43,39,shades[i][j],"white",.8)
text(308,1283,"Isoform × sample count matrix",17,"muted")
rect(52,1296,493,39,"teal_pale",None,radius=4)
text(298.5,1321,"Counts → within-gene usage → group summaries",18,"teal",False,"middle")
text(52,1361,"Each assigned molecule contributes to one isoform.",17,"muted")

# f | Optional modification analysis: normalize callers, then join exact mapping.
panel("f","Resolve RNA modifications by isoform*",617,1007,611)
text(636,1048,"Dorado modBAM / m6Anet calls",19,"purple",True)
arrow(1030,1042,1060,1042,"purple",1.6,6)
text(1073,1048,"Normalize sites",18,"purple")
text(636,1076,"Join unique assignments; retain per-read call states",17.5,"muted")
for x,label in [(837,"Site 1"),(975,"Site 2"),(1120,"Site 3")]:
    text(x,1110,label,17,"muted",False,"middle")
    line(x,1125,x,1246,"rule",1.2,(3,3))

# Place sites at fixed genomic positions. Site 2 is absent in the skipped exon.
site_x=[837,975,1120]
exons_mod=[E,SKIP,SHORT3]
states=[[['mod','mod'],['mod','unmod'],['mod','unmod']],
        [['unmod','unmod'],['absent'],['mod','unmod']],
        [['unknown','unmod'],['mod','unmod'],['unmod','unmod']]]
for i,(exons,cc) in enumerate(zip(exons_mod,["teal","blue","orange"])):
    y=1140+46*i
    text(638,y+6,f"I{i+1}",18,cc,True)
    track(770,y,405,exons,cc,11)
    for xx,observations in zip(site_x,states[i]):
        if observations==['absent']:
            rect(xx-10,y-11,20,22,"white")
            line(xx-6,y-5,xx+6,y+5,"gray",1.5)
            line(xx-6,y+5,xx+6,y-5,"gray",1.5)
            continue
        for j,state in enumerate(observations):
            yy=y-8+j*16
            if state=='mod':circle(xx,yy,6.3,"purple","white",1.0)
            elif state=='unmod':circle(xx,yy,6.3,"white","purple",1.6)
            elif state=='unknown':
                circle(xx,yy,6.7,"white","gray",1.2)
                text(xx,yy+4.3,"?",12,"muted",True,"middle")

legend_y=1280
circle(645,legend_y-5,5.8,"purple")
text(658,legend_y,"Modified",16,"muted")
circle(757,legend_y-5,5.8,"white","purple",1.5)
text(770,legend_y,"Unmodified",16,"muted")
circle(888,legend_y-5,6.5,"white","gray",1.1)
text(888,legend_y-1,"?",12,"muted",True,"middle")
text(902,legend_y,"Unknown",16,"muted")
line(1016,legend_y-10,1026,legend_y,"gray",1.4)
line(1016,legend_y,1026,legend_y-10,"gray",1.4)
text(1036,legend_y,"Site absent",16,"muted")

rect(636,1296,574,39,"purple_pale",None,radius=4)
text(923,1321,"Modified fraction = modified / callable molecules",18,"purple",False,"middle")
text(636,1361,"Coverage QC · Wilson intervals · effect-size contrasts",17,"muted")
cv.restoreState();svg.append('</g>');YOFF=0

# Figure-wide notes distinguish scientific cartoons from measured results.
line(32,1656,1228,1656,"rule",1.1)
text(32,1678,"Schematic tracks, support values and matrix intensities.",16,"muted")
text(1228,1678,"* Optional modification analysis; contrasts are descriptive.",16,"muted",False,"end")

cv.showPage();cv.save()
svg.append('</svg>')
(OUT/"trackcluster_rs_fig1.svg").write_text("\n".join(svg)+"\n")
(OUT/"trackcluster_rs_fig1.text-audit.json").write_text(json.dumps(audit_text,indent=2,ensure_ascii=False)+"\n")
outside=[t for t in audit_text if t['x']<0 or t['x']+t['width']>W or t['y']>H]
if outside: raise RuntimeError(f"Text outside canvas: {outside}")
print(f"SVG: {OUT/'trackcluster_rs_fig1.svg'}")
print(f"PDF: {PDF}")
print(f"Page: 183 × {H/W*183:.1f} mm; {len(audit_text)} editable text labels")
