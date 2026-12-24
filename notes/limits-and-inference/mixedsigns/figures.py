"""Plot the recorded simulation summaries with Pillow. No plotting service or network."""
import csv
from functools import lru_cache
from math import ceil, floor, log10
from PIL import Image, ImageDraw, ImageFont
from model import HERE

S = 2
W = 1340
INK = "#162e40"
MUTED = "#475f73"
LIGHT = "#e0e6ea"
COLORS = ("#007e74","#c14d13","#376ac1","#953f97","#454545")
NVALS = (25,50,100,200)
MODELS = ("D1","D2","D3","D4","D5")
PANELS = (
    ("covariance","Edge covariances",(("adj","n × adjacent covariance"),("dis","n² × disjoint covariance"))),
    ("mean","Marginal edge probability",(("mean_abs","n × absolute error against ρ"),)),
    ("moves","Glauber move probabilities",(("qplus","n² × variance of Q₊"),("qminus","n² × variance of Q₋"))),
    ("local","Edge count and fitted rounded normal",(("ks","Maximum CDF error"),("local","Maximum probability mass error"))),
    ("fixed","Wedges at fixed edge count",(("bias_z","Mean error in units of predicted SD"),
           ("sd_ratio","Observed SD / predicted SD"),("wks","Kolmogorov distance to N(0, 1)"))),
    ("mixing","Autocorrelation in Glauber sweeps",(("iat_m","Integrated time for M"),("iat_w","Integrated time for W"))),
)


@lru_cache(maxsize=None)
def font(size,bold):
    return ImageFont.truetype("DejaVuSans"+("-Bold" if bold else "")+".ttf",size*S)


def scale(points):
    return [int(round(z*S)) for z in points]


def draw_plot(data, file, title, panels):
    islog = file=="local"
    show_limit = file in ("covariance","moves","mean")
    H = 208+338*len(panels)
    im = Image.new("RGB",(W*S,H*S),"white")
    d = ImageDraw.Draw(im)
    def label(x,y,t,size=19,ink=INK,bold=False,anchor="lm"):
        d.text(scale((x,y)), t, fill=ink, font=font(size,bold), anchor=anchor)
    def line(x,y,x1,y1,color,thick=1):
        d.line(scale((x,y,x1,y1)), fill=color, width=round(thick*S))
    def mark(x,y,i):
        color = COLORS[i]
        box = scale((x-5,y-5,x+5,y+5))
        if i==0:
            d.ellipse(box, fill=color)
        elif i==1:
            d.rectangle(box,fill=color)
        elif i==2:
            d.polygon(scale((x-6,y+5,x+6,y+5,x,y-6)),fill=color)
        elif i==3:
            d.polygon(scale((x+7,y,x,y+7,x-7,y,x,y-7)),fill=color)
        else:
            line(x-5,y-5,x+5,y+5,color,3)
            line(x-5,y+5,x+5,y-5,color,3)

    label(32,34,title,31,bold=True)
    for i,model in enumerate(MODELS):
        x = 56+114*i
        line(x-20,86,x+20,86,COLORS[i],2)
        mark(x,86,i)
        label(x+28,86,model+("  (outside D)" if i==4 else ""),19,bold=True)
    label(W-38,86,"Bars show ±1 block bootstrap SE",18,MUTED,anchor="rm")
    line(32,116,W-32,116,LIGHT,2)
    for j,(key,metric) in enumerate(panels):
        # Same vertical axis for the two densities.
        values = []
        ref = 1 if key=="sd_ratio" else 0
        for r in data.values():
            values += [r[key]+a*r[key+"_se"] for a in (-1,1)]
            if show_limit:
                values.append(r[key+"_limit"])
        if islog:
            assert min(values)>0
            values = [log10(v) for v in values]
            lo,hi = min(values)-.08,max(values)+.08
            ticks = [log10(c)+k for k in range(floor(lo),ceil(hi)+1)
                     for c in (1,1.5,2,3,5,7) if lo<=log10(c)+k<=hi]
            if len(ticks)>6:
                ticks = ticks[::2]
        else:
            lo,hi = min(values+[ref]),max(values+[ref])
            if key.startswith("iat"):
                lo = min(values)
            step = 10.**floor(log10((hi-lo)/4))
            step *= next(k for k in (1,1.5,2,2.5,3,4,5,7.5,10) if 4*k*step>=hi-lo)
            lo,hi = lo-.24*step,hi+.24*step
            ticks = [k*step for k in range(ceil(lo/step),floor(hi/step)+1)]
        top = 184+j*338
        def yy(t):
            return top+226*(hi-t)/(hi-lo)
        def y(v):
            return yy(log10(v) if islog else v)
        for side,rho in enumerate((.3,.5)):
            left = 110+side*660
            right = left+532
            label(left-8,top-34,metric,19,bold=True)
            label(right,top-34,f"ρ = {rho}",19,ink=MUTED,anchor="rm")
            for t in ticks:
                row = yy(t)
                label(left-13,row,f"{10**t if islog else t:.3g}",16,MUTED,anchor="rm")
                line(left,row,right,row,LIGHT)
            if not islog and lo<=ref<=hi:
                line(left,yy(ref),right,yy(ref),"#96acbb",2)
            line(left,top+226,right,top+226,"#96acbb")
            def base(k):
                return left+36+(398 if show_limit else 460)*k/3
            for k,n in enumerate(NVALS):
                label(base(k),top+249,str(n),17,MUTED,anchor="mm")
            if show_limit:
                label(right-23,top+249,"limit",16,MUTED,anchor="mm")
            for i,model in enumerate(MODELS):
                previous = None
                color = COLORS[i]
                for k,n in enumerate(NVALS):
                    r = data[model,rho,n]
                    v,err = r[key],r[key+"_se"]
                    x = base(k)+(i-2)*6
                    if previous is not None:
                        line(*previous,x,y(v),color,2)
                    previous = x,y(v)
                    line(x,y(v-err),x,y(v+err),color,1.4)
                    for w in (v-err,v+err):
                        line(x-3,y(w),x+3,y(w),color,1.4)
                    mark(x,y(v),i)
                if show_limit:
                    mark(right-23+(i-2)*8,y(r[key+"_limit"]),i)
    foot = {"covariance":"The last column shows G2 limits. For D5 these are extrapolations.",
            "local":"Logarithmic vertical axes. Finite histograms have a positive sampling error.",
            "fixed":"The predicted mean and SD use p = M/N with M rounded to the nearest integer to Nρ.",
            "mixing":"One sweep consists of N random updates. The sum of autocorrelations stops at lag 10."}
    if show_limit:
        foot[file] = foot["covariance"]
    label(32,H-38,"Horizontal axis gives n on a doubling scale. "+foot.get(file,"Points are offset for legibility."),17,MUTED)
    im.resize((W,H),Image.Resampling.LANCZOS).save(HERE/(file+".png"),optimize=True)


def main():
    with open(HERE/"simulation.csv") as f:
        data = {(r["model"],float(r["rho"]),int(r["n"])):{k:float(v) for k,v in r.items()
                if k!="model" and v} for r in csv.DictReader(f)}
    for setting in PANELS:
        draw_plot(data,*setting)


if __name__ == "__main__":
    main()
