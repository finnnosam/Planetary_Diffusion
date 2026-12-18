"""Modern depth comparison and the exchange of the Laramide supply."""
from path250 import OUT, read
from figure245 import plt, INK, RUST, BLUE

TEAL = '#137970'


def main():
    fig = plt.figure(figsize=(12,6))
    def label(x,y,text,size=10,**kwargs):
        fig.text(x,y,text,fontsize=size,color=INK,**kwargs)
    label(.052,.92,'How far does a change at the trench reach?',20,weight='bold')
    label(.052,.853,'Modern slab depths in the Americas and the fate of material buried along the Laramide margin 50–99 million years ago',11)
    a,b = [fig.add_axes([x,.278,.365,.447]) for x in (.103,.59)]
    modern = {(row['region'],row['mode']):float(row['mae']) for row in read(OUT/'modern.csv')
              if row['source']=='local' and row['lo']=='0' and row['hi']=='660'}
    a.set_title('Depth error against Slab2 (km)',loc='left',weight='bold',color=INK,pad=15)
    for j,(region,title) in enumerate([('sam','South America'),('cam','Central America')]):
        y = 3.5-2*j
        a.text(0,y+.39,title,weight='bold',color=INK,fontsize=10)
        for i,(mode,name,color) in enumerate([('original','58°',BLUE),('bend','32° / 58°',TEAL),('both','+ motion',RUST)]):
            x = modern[region,mode]
            a.barh(y-.4*i,x,.31,color=color)
            a.text(-9,y-.4*i,name,ha='right',va='center',fontsize=9,color=color)
            a.text(x+5,y-.4*i,f'{x:.0f}',va='center',fontsize=10,color=color)
    a.set(xlim=(0,400),xticks=[0,100,200,300,400],ylim=(.3,4.15))
    b.set_title('Share now at 1,700–2,500 km depth',loc='left',weight='bold',color=INK,pad=15)
    cross = {(row['source'],row['donor']):100*float(row['deep']) for row in read(OUT/'crossed.csv')
             if row['mode']=='both' and row['selection']=='all'}
    stop = int(max(cross.values())/5+1)*5
    for j,(source,title) in enumerate([('local','Prescribed background'),('repaired','Reconstructed background')]):
        y = 3.36-2*j
        b.text(0,y+.53,title,color=INK,weight='bold',fontsize=10)
        for i,(donor,name,color) in enumerate([('local','Local',BLUE),('repaired','E3',TEAL)]):
            x = cross[source,donor]
            b.barh(y-.6*i,x,.45,color=color)
            b.text(-.02*stop,y-.6*i,name,ha='right',va='center',fontsize=10,color=color)
            b.text(x+.014*stop,y-.6*i,f'{x:.2f}%',va='center',fontsize=10,color=color)
    b.set(xlim=(0,stop*1.15),ylim=(.3,4.15),xticks=range(0,stop+1,5))
    for axes in (a,b):
        axes.spines[:].set_visible(False)
        axes.set_axisbelow(True)
        axes.grid(color='#e1e8ea',axis='x')
        axes.set_yticks([])
        axes.tick_params(length=0,pad=5,colors=INK,labelsize=9)
    label(.052,.158,'The bend occurs at 125 km. Motion follows the overriding',9.5)
    label(.052,.119,'plate until 660 km. Errors use the same mapped parcels',9.5)
    label(.052,.080,'in each test of the local prescribed history.',9.5)
    label(.544,.158,'Each background receives the local or reconstructed (E3)',9.5)
    label(.544,.119,'Laramide input. All four runs use the bend and motion.',9.5)
    label(.544,.080,'Shares are weighted by the original thermal anomaly.',9.5)
    fig.savefig(OUT/'paths.png',dpi=125)


if __name__=='__main__':
    main()
