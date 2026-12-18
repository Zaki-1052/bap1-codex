# investigations/contacts/code/plot_style.py
"""Shared choices for linked scientific figures."""
from common import *
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

INK='#1e3040'
SECOND='#415666'
RUST='#bb4929'
BLUE='#235d91'
PURPLE='#7e5094'
GREEN='#14776e'
COLORS={'total':INK,'hmc':BLUE,'mc':RUST,'fraction':PURPLE}
RAMP=LinearSegmentedColormap.from_list('contrast',['#18466c','#4685b0','#b5d2e3','#f6f6f2','#f3c9b4','#d77a4f','#9f321c'])
mpl.rcParams.update({'font.size':9.2,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0,
                     'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'genomic_contacts','font.family':'DejaVu Sans',
                     'axes.labelcolor':INK,'text.color':INK,'xtick.color':SECOND,'ytick.color':SECOND,'axes.edgecolor':SECOND})

def save(fig,stem):
    fig.savefig(FIG/f'{stem}.png',dpi=230,facecolor='white')
    fig.savefig(FIG/f'{stem}.pdf',facecolor='white',metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(FIG/f'{stem}.svg',facecolor='white',metadata={'Date':None})
    fig.savefig(Path(os.environ['TMPDIR'])/f'{stem}.png',dpi=115,facecolor='white')
    plt.close(fig)

def tab(name):
    return pd.read_csv(OUT/name,sep='\t')

def number(v,n=2):
    return ('{:+.'+str(n)+'f}').format(v).replace('-','−') if abs(v)>=.5*10**-n else f'{0:.{n}f}'

def heading(fig,title,sub,top=.97,x=.052):
    fig.text(x,top,title,fontsize=17,fontweight='bold',va='top')
    fig.text(x,top-.040,sub,fontsize=10.5,color=SECOND,va='top')

def panel(ax,letter,title,subtitle=None):
    ax.text(-.04,1.09,letter,transform=ax.transAxes,va='bottom',fontweight='bold',color=BLUE,fontsize=12)
    ax.text(.041,1.09,title,transform=ax.transAxes,va='bottom',fontweight='bold',fontsize=11)
    if subtitle:
        ax.text(-.04,1.029,subtitle,transform=ax.transAxes,va='bottom',color=SECOND,fontsize=8.7)
