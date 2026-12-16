import json, collections, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams['font.family']=sys.argv[5] if len(sys.argv)>5 else 'Helvetica'; rcParams['pdf.fonttype']=42; rcParams['svg.fonttype']='none'

sets={k:set(v) for k,v in json.load(open(sys.argv[1])).items()}
doms=['L1','L2/3','L5','L6','WM','Astro-GM','VAC']
col={'L1':'#fdbf6f','L2/3':'#1f78b4','L5':'#33a02c','L6':'#ff7f00','WM':'#999999','Astro-GM':'#6a3d9a','VAC':'#cc79a7'}
genes=set().union(*sets.values())
memb=collections.defaultdict(list)
for g in genes: memb[tuple(k for k in doms if g in sets[k])].append(g)
ranked=sorted(memb.items(), key=lambda kv:(-len(kv[1]), [doms.index(d) for d in kv[0]]))
mode=sys.argv[2]  # 'top15plus2' or 'min5'
if mode=='min5':
    show=[kv for kv in ranked if len(kv[1])>=5]
else:
    show=[kv for kv in ranked if len(kv[1])>=9] if mode=='min9plus2' else ranked[:15]
    for key in (tuple(doms), ('VAC',)):
        if key not in [k for k,_ in show]: show.append((key, memb[key]))
    # keep size order
    show=sorted(show, key=lambda kv:(-len(kv[1]), [doms.index(d) for d in kv[0]]))
n=len(show)
W=float(sys.argv[4]) if len(sys.argv)>4 else 388*(1+0.0385*(n-15))
fig=plt.figure(figsize=(W/72, 273/72))
# layout
left_w=0.17; gap=0.02
ax_bar=fig.add_axes([0.36, 0.46, 0.61, 0.50])   # intersection bars
ax_dot=fig.add_axes([0.36, 0.12, 0.61, 0.32])   # dot matrix
ax_set=fig.add_axes([0.035, 0.12, 0.19, 0.32])   # set sizes
xs=list(range(n))
sizes=[len(v) for _,v in show]
ax_bar.bar(xs, sizes, color='#4d4d4d', width=0.62)
for x,s in zip(xs,sizes):
    key=show[x][0]
    lab=str(s)+('\u2020' if (mode!='min5' and key in (tuple(doms),('VAC',))) else '')
    ax_bar.text(x, s+6, lab, ha='center', va='bottom', fontsize=8, color='#333333')
ax_bar.set_xlim(-0.6, n-0.4); ax_bar.set_ylim(0, 500)
ax_bar.set_xticks([]); ax_bar.set_ylabel('Shared DEGs', fontsize=10)
ax_bar.set_yticks([0,100,200,300,400,500]); ax_bar.tick_params(labelsize=9)
for s in ('top','right'): ax_bar.spines[s].set_visible(False)
ax_bar.spines['bottom'].set_visible(False)
# dot matrix
for i,(key,_) in enumerate(show):
    ys=[]
    for j,d in enumerate(doms):
        on=d in key
        ax_dot.plot(i, j, 'o', ms=6.5, color=('#333333' if on else '#d9d9d9'), zorder=3)
        if on: ys.append(j)
    if len(ys)>1: ax_dot.plot([i,i],[min(ys),max(ys)], color='#333333', lw=1.6, zorder=2)
ax_dot.set_xlim(-0.6, n-0.4); ax_dot.set_ylim(len(doms)-0.5, -0.5)
ax_dot.set_yticks(range(len(doms))); ax_dot.set_yticklabels(doms, fontsize=10)
ax_dot.set_xticks([]);
for s in ('top','right','bottom','left'): ax_dot.spines[s].set_visible(False)
ax_dot.tick_params(length=0)
# set sizes
ss=[len(sets[d]) for d in doms]
ax_set.barh(range(len(doms)), ss, color=[col[d] for d in doms], height=0.62)
ax_set.set_ylim(len(doms)-0.5, -0.5); ax_set.invert_xaxis()
ax_set.set_yticks([]); ax_set.set_xticks([0,300,600]); ax_set.tick_params(labelsize=9)
ax_set.set_xlabel('DEGs / domain', fontsize=10)
for s in ('top','right','left'): ax_set.spines[s].set_visible(False)
# mark the appended columns in top15plus2 mode
out=sys.argv[3]
fig.savefig(out+'.png', dpi=300); fig.savefig(out+'.pdf')
print('columns', n, [(len(v),'+'.join(k)) for k,v in show])
