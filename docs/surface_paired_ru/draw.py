"""Rebuild the guide from the archived CSVs. No solver or network needed."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import eval_jacobi, roots_jacobi, roots_legendre
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter, FixedLocator, NullFormatter
from matplotlib.patches import Polygon
from check import read, diagnostics

root = Path(__file__).parent
D = root / "data"
F = root / "build"
F.mkdir(exist_ok=True)
ink, blue, teal, orange = "#122C43", "#245BB2", "#00766E", "#BC5015"
light, pale, faint = "#CDDFE8", "#E6F3F4", "#446274"
for font in Path("/usr/share/fonts/truetype/lato").glob("*.ttf"):
    font_manager.fontManager.addfont(font)
face = "Lato" if any(f.name=="Lato" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"
plt.rcParams.update({
    "font.family": [face, "DejaVu Sans"], "mathtext.fontset": "stixsans",
    "font.size": 10.6, "axes.labelcolor": ink, "text.color": ink,
    "xtick.color": faint, "ytick.color": faint, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": light,
    "grid.linewidth": .53, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.titlesize": 11.6, "axes.axisbelow": True, "axes.edgecolor": light,
    "legend.framealpha": 1, "legend.edgecolor": light, "axes.titlepad": 9,
    "xtick.labelsize": 9.2, "ytick.labelsize": 9.2,
    "legend.fontsize": 9.6, "pdf.fonttype": 42, "lines.linewidth": 1.65,
})
sizes = (20, 40, 80)
variants = [("iitm", "IITM", ink, "-"), ("surface", "Поверхность", orange, "--"),
            ("paired", "Пары путей", teal, "-")]


def fmt(a, k=2):
    if isinstance(a, str):
        return a
    return (f"{a:.{k}f}".replace(".", ",").replace("-", "−"))


def axis(a):
    a.yaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:g}".replace(".", ",").replace("-", "−")))


def save(fig, name, legend=None):
    if legend is not None:
        handles, labels = legend.get_legend_handles_labels()
        fig.legend(handles, labels, ncol=len(handles), loc="upper center", bbox_to_anchor=(.5, 1),
                   borderpad=.5, handlelength=2.9)
    fig.savefig(F / (name + ".pdf"), transparent=True, metadata={"CreationDate": None})
    plt.close(fig)


def data(x):
    return [read(D / f"{law}{x}.csv")[1] for law, *_ in variants]


def compare():
    fig, panels = plt.subplots(1, 3, figsize=(10.45, 3.27))
    for a, ka in zip(panels, sizes):
        for v, (_, label, c, style) in zip(data(ka), variants):
            a.plot(range(165, 181), v[165:, 0], label=label, color=c, ls=style,
                   marker="o", markersize=3.1)
        a.set_title(fr"$ka={ka}$")
        a.set_xlim(164.6, 180.5)
        a.set_xticks([165, 170, 175, 180])
        a.set_xlabel("Угол рассеяния, °")
        axis(a)
    panels[0].set_ylabel(r"$M_{11}$, мкм$^2$/ср")
    fig.subplots_adjust(left=.07, right=.985, bottom=.185, top=.71, wspace=.23)
    save(fig, "back", panels[0])


def shape():
    fig, panels = plt.subplots(1, 3, figsize=(10.45, 3.04), gridspec_kw={"width_ratios":[1., 1., 1.4]})
    for a in panels:
        a.set_aspect("equal")
        a.axis("off")
    a = panels[0]
    ang = np.arange(6) * np.pi/3
    r = .5
    poly = np.column_stack((r*np.cos(ang), r*np.sin(ang)))
    a.add_patch(Polygon(poly, fc=pale, ec=blue, lw=1.6))
    for p in poly:
        a.plot([0,p[0]], [0,p[1]], color=light, lw=.9)
    a.annotate("", (-r,0), (r,0), arrowprops=dict(arrowstyle="<->",color=ink))
    a.annotate("", (.29,-r*np.sqrt(3)/2), (.29,r*np.sqrt(3)/2), arrowprops=dict(arrowstyle="<->",color=teal))
    a.text(-.16,.045, "D", color=ink, va="bottom", fontweight="bold")
    a.text(.33,.085, "W", color=teal, fontweight="bold")
    a.set(xlim=(-.6,.6), ylim=(-.57,.57))
    a.set_title("Основание")
    a = panels[1]
    a.add_patch(Polygon([[-.35,.5],[.35,.5],[.35,-.5],[-.35,-.5]],fc=pale,ec=blue,lw=1.55))
    a.annotate("",(-.35,.56),(.35,.56),arrowprops=dict(arrowstyle="<->",color=ink))
    a.annotate("",(-.41,.5),(-.41,-.5),arrowprops=dict(arrowstyle="<->",color=ink))
    a.text(-.5,0,"H",ha="center",fontweight="bold")
    a.text(0,.59,"D",ha="center",fontweight="bold")
    a.text(0,.05,"Тип 1",ha="center",fontsize=12,color=blue,fontweight="bold")
    a.text(0,-.08,"сплошной",ha="center")
    a.set(xlim=(-.6,.58),ylim=(-.57,.69))
    a.set_title("Осевое сечение")
    a = panels[2]
    p=[(-.35,.5),(0,.1),(.35,.5),(.35,-.5),(0,-.1),(-.35,-.5)]
    a.add_patch(Polygon(p,fc=pale,ec=blue,lw=1.55))
    for y in [-.5,.5]:
        a.plot([-.35,.35],[y,y],ls="--",color=faint,lw=.9)
    for y,z in [(.5,.1),(.1,-.1)]:
        a.annotate("",(.5,y),(.5,z),arrowprops=dict(arrowstyle="<->",color=teal))
        a.plot([0,.53],[z,z],color=faint,lw=.7,ls=":")
    a.text(.54,.28,r"$h=0{,}4H$",va="center",color=teal)
    a.text(.54,0,r"$0{,}2H$",va="center",color=teal)
    a.text(0,.37,"воздух",ha="center",color=faint,fontsize=9.4)
    a.text(0,.0,"лёд",ha="center",va="center",color=blue,fontweight="bold")
    a.text(0,-.4,"воздух",ha="center",color=faint,fontsize=9.4)
    a.set(xlim=(-.52,1.),ylim=(-.6,.6))
    a.set_title(r"Тип 10, $\mu=0{,}8$")
    fig.subplots_adjust(left=.05,right=.981,top=.81,bottom=.02,wspace=.18)
    save(fig,"shape")


def kernel():
    fig, (a,b) = plt.subplots(1,2,figsize=(10.45,3.55))
    u=np.linspace(0,12,1201)
    z=np.cos(np.deg2rad(u))
    roots=[]
    for l,c in zip([38,72,132],[orange,blue,teal]):
        f=(1+z)*eval_jacobi(l-1,1,2,z)/(2*l)
        assert abs(f[0]-1)<1e-14
        r=np.rad2deg(np.arccos(roots_jacobi(l-1,1,2)[0][-1]))
        roots.append(r)
        a.plot(u,f,label=fr"$L={l}$",color=c)
        a.scatter([r],[0],s=22,c=c,zorder=4)
        b.plot(u*(l+1),f,color=c)
        # GL is exact for this window squared through degree 2L.
        xi,wi=roots_legendre(l+1)
        w=(1+xi)*eval_jacobi(l-1,1,2,xi)/(2*l)
        assert abs((wi@w**2)*l*(l+2)/2-1)<1.e-8
    for ax,lim,label in [(a,12,"Отклонение от 180°, градусы"),(b,670,r"$(L+1)\,(180^\circ-\theta)$, градусы")]:
        ax.axhline(0,color=faint,lw=.78)
        ax.set_xlim(0,lim)
        ax.set_ylim(-.19,1.065)
        ax.set_xlabel(label)
        axis(ax)
    a.set_title("Ширина главного лепестка")
    a.set_ylabel(r"Множитель амплитуды $w_L$")
    b.set_title("Масштаб угла с учётом порядка")
    fig.subplots_adjust(left=.065,right=.985,top=.75,bottom=.164,wspace=.19)
    save(fig,"window",a)
    (F/"zeros.tex").write_text(", ".join(fmt(v,2)+"°" for v in roots)+"\n")


def angular():
    m = data(40)
    fig, panels = plt.subplots(2, 4, figsize=(10.45, 4.98))
    for j,(a,k) in enumerate(zip(panels.flat, ("11","12","21","22","33","34","43","44"))):
        for v,(_,lab,c,style) in zip(m,variants):
            a.plot(np.arange(181), v[:,j]/(v[:,0] if j else 1), color=c, ls=style,
                   lw=1.35 if lab=="IITM" else 1.18, label=lab)
        a.set_xlim(0,180)
        a.set_xticks([0,45,90,135,180])
        if j==0:
            a.set_yscale("log")
            a.set_title(r"$M_{11}$, мкм$^2$/ср", fontsize=10.6)
        else:
            axis(a)
            a.set_title(r"$M_{"+k+r"}/M_{11}$")
        a.tick_params(labelsize=8.5)
        if j>=4:
            a.set_xlabel("Угол, °", fontsize=9.4)
    fig.subplots_adjust(left=.055, right=.985, bottom=.105, top=.825, wspace=.34, hspace=.51)
    save(fig,"elements",panels[0,0])


def hollow():
    fig, panels = plt.subplots(1,2,figsize=(10.45,3.05))
    for name,lab,c,ls in [("iitm","IITM",ink,"-"), ("strict","Строгая поверхность",orange,"--"),
                          ("paired","Пары путей",teal,"-")]:
        t,v=read(D / ("hollow20_"+name+".csv"))
        sub=t>=169
        for a,val in zip(panels,[v[:,0],v[:,3]/v[:,0]]):
            a.plot(t[sub],val[sub],color=c,ls=ls,marker="o",markersize=3.6,label=lab)
    for a,title in zip(panels,[r"$M_{11}$, мкм$^2$/ср",r"$M_{22}/M_{11}$"]):
        a.set_xlim(168.75,180.25)
        a.set_xticks([169,171,173,175,177,179,180])
        a.set_xlabel("Угол рассеяния, °")
        a.set_title(title)
        axis(a)
    fig.subplots_adjust(left=.06,right=.987,bottom=.18,top=.725,wspace=.22)
    save(fig,"hollow",panels[0])


def sample():
    q=np.genfromtxt(D/"series.csv",delimiter=",",names=True,dtype=None,encoding="utf-8")
    q=q[np.argsort(q["ka"])]
    x=q["ka"]
    assert len(x)==157 and (x>=10).sum()==68
    fig,panels=plt.subplots(1,2,figsize=(10.45,3.5))
    for a,tag,title in zip(panels,["M11","LDR"],[r"Ошибка $M_{11}(180^\circ)$, %",r"Абсолютная разность LDR"]):
        for k,lab,c in [("surface","Поверхность",orange), ("paired","Пары путей",teal)]:
            v=abs(q[k+"_"+tag]-q["IITM_"+tag])
            if tag=="M11":
                v=100*v/q["IITM_M11"]
            a.scatter(x,v,s=10,c=c,alpha=.46,edgecolors="none")
            # The line describes neighbouring samples. Do not extrapolate it.
            trend=np.array([np.median(v[i-3:i+4]) for i in range(3,len(x)-3)])
            a.plot(x[3:-3],trend,c=c,label=lab)
        a.set_xscale("log")
        a.set_xlim(.215,232)
        a.xaxis.set_major_locator(FixedLocator([.25,.5,1,2,5,10,20,50,100,200]))
        a.xaxis.set_minor_formatter(NullFormatter())
        a.xaxis.set_major_formatter(FuncFormatter(lambda x,i:f"{x:g}".replace(".",",")))
        a.tick_params(axis="x",labelsize=8.4)
        a.set_xlabel(r"Размерный параметр $ka$")
        a.set_title(title)
        a.axvline(10,c=faint,ls=":",lw=1.)
        axis(a)
        a.set_ylim(bottom=0)
    panels[0].set_yscale("symlog",linthresh=50)
    panels[0].yaxis.set_major_locator(FixedLocator([0,25,50,100,200,400,800]))
    panels[0].yaxis.set_minor_formatter(NullFormatter())
    axis(panels[0])
    fig.subplots_adjust(left=.052,right=.987,bottom=.17,top=.735,wspace=.18)
    save(fig,"series",panels[0])


def table(name,head,rows):
    lines=[r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l"+"r"*(len(head)-1)+r"@{}}",
           r"\toprule"," & ".join(r"\textbf{"+s+"}" for s in head)+r"\\",r"\midrule"]
    for row in rows:
        assert len(row)==len(head)
        lines.append(" & ".join(str(s) for s in row)+r"\\")
    lines+=[r"\bottomrule",r"\end{tabular*}"]
    (F/(name+".tex")).write_text("\n".join(lines)+"\n")


def tables():
    with (D/"operators.csv").open() as f:
        pairs = list(csv.DictReader(f))
    modes = []
    for z in pairs:
        assert len({z[a+"_using_"+b] for a in ("in","out") for b in ("iitm","bem")}) == 1
        modes.append([z["ka"], z["L"], z["ref"], fmt(float(z["I_bem_E"])),
                      fmt(float(z["MBS_vs_IITM_E"])), fmt(float(z["MBS_vs_BEM_E"])),
                      z["in_using_iitm"].replace(",",", ")])
    table("op",[r"$ka$",r"$L$","ref","BEM / IITM","MBS-fast / IITM","MBS-fast / BEM","Худшая мода"],modes)
    rows=[]
    for x in sizes:
        r,s,p=data(x)
        t=np.arange(181)
        base=diagnostics(t,s,r)
        pair=diagnostics(t,p,r)
        for tag,z in [("поверхность",base),("пары",pair)]:
            rows.append([str(x) if z==base else "",tag,fmt(z["M11_180"],5),fmt(z["back_pct"]),
                         fmt(z["cone_pct"]),fmt(z["I11_pct"],3),fmt(z["E8_pct"],4),fmt(z["LDR"],4),
                         fmt(diagnostics(t,r,None)["LDR"],4)])
    table("agreement",[r"$ka$","Закон",r"$M_{11}(180^\circ)$",r"$B$, \%",r"$C$, \%",
                       r"$I$, \%",r"$E_8$, \%","LDR","LDR IITM"],rows)
    with (D/"timings.csv").open()as f:
        time=list(csv.DictReader(f))
    assert len(time)==84
    values=[]
    for dev in ["cpu","cuda"]:
        for x in sizes:
            if dev=="cpu" and x==80:
                continue
            def col(variant,key):
                tt=[float(a[key]) for a in time if a["device"]==dev and int(a["ka"])==x
                    and a["series"]==variant]
                assert len(tt)==4
                return float(np.median(tt))
            base=col("initial","total_s")
            surface=col("surface_eps","total_s")
            paired=col("paired_eps","total_s")
            values.append(["CPU" if dev=="cpu" else "GPU",x,fmt(base,3),fmt(surface,3),fmt(paired,3),
                           fmt(col("paired_eps","build_s"),3),fmt(col("paired_eps","avg_s"),3),
                           fmt(100*(paired/surface-1),1)])
    table("timing",["Режим",r"$ka$","Ранее, с","Сетка, с","С парами, с","Сборка, с","Среднее, с",
                    r"За пары, \%"], values)
    values=[]
    for x in sizes:
        def row(code):
            return next(s for s in time if s["device"]=="cuda" and int(s["ka"])==x and s["series"]==code)
        z=row("paired_eps")
        values.append([x,*(z[k] for k in ("lin","lout","nt","nphi","nout","directions")),
                       row("initial")["detectors"]+" → "+z["detectors"],
                       fmt(float(z["block_bytes"])/2**20,1)])
    table("grid",[r"$ka$",r"$L_i$",r"$L_o$",r"$N_t$",r"$N_\varphi$",r"$N_o$",
                  "Падения","Детекторы","Блоки, МиБ"],values)


if __name__=="__main__":
    compare()
    shape()
    kernel()
    angular()
    hollow()
    sample()
    tables()
