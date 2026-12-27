"""references.bib from Crossref records (key -> DOI)."""
import json, urllib.request, re, time
K=dict(harrison2002='10.1073/pnas.262514499',dunlop1990='10.1088/0034-4885/53/6/002',krasa2011='10.1111/j.1365-246X.2011.04956.x',worm1987='10.1016/0031-9201(87)90174-9',ge2025='10.1029/2025GL117107',
skomski2000='10.1063/1.373149',hernando1995='10.1103/PhysRevB.51.3281',bedanta2009='10.1088/0022-3727/42/1/013001',zheng2005='10.1016/j.physa.2005.03.022',both2026='10.1038/s41586-026-11191-2',cowan2010='10.1239/aap/1269611142',nagel2005='10.1239/aap/1134587744',
krapivsky1994='10.1103/PhysRevE.50.3502',onsager1944='10.1103/PhysRev.65.117',mccoy1967='10.1103/PhysRev.162.436',lee1952='10.1103/PhysRev.87.410',fortuin1972='10.1016/0031-8914(72)90045-6',burton1989='10.1007/BF01217735',harris1974='10.1088/0022-3719/7/9/009',weinrib1983='10.1103/PhysRevB.27.413',
dotsenko1983='10.1080/00018738300101541',shalaev1994='10.1016/0370-1573(94)90086-8',dudka2016='10.1103/PhysRevB.93.224422',bagamery2005='10.1103/PhysRevB.72.094202',reis1997='10.1103/PhysRevB.56.6013',dasgupta2009='10.1103/PhysRevE.80.025101',abraham2014='10.1103/PhysRevLett.113.077204',abraham2017='10.1103/PhysRevE.96.042154',
swendsen1987='10.1103/PhysRevLett.58.86',salas2000='10.1023/A:1018611122166',durin2000='10.1103/PhysRevLett.84.4705',zapperi1998='10.1103/PhysRevB.58.6353',cizeau1997='10.1103/PhysRevLett.79.4669',durin2006='10.1088/1742-5468/2006/01/P01002',spasojevic1996='10.1103/PhysRevE.54.2531',bohn2018='10.1038/s41598-018-29576-3',laurson2014='10.1103/PhysRevB.89.104402',kim2003='10.1103/PhysRevLett.90.087203',ryu2007='10.1038/nphys659',puppin2000='10.1103/PhysRevLett.84.5415',sethna1993='10.1103/PhysRevLett.70.3347',sethna2001='10.1038/35065675',rosso2009='10.1103/PhysRevB.80.144204',dahmen1996='10.1103/PhysRevB.53.14872',perkovic1999='10.1103/PhysRevB.59.6106',spasojevic2011='10.1103/PhysRevLett.106.175701',drossel1998='10.1007/s100510050339',zhou2010='10.1103/PhysRevE.82.031139',qin2012='10.1088/1751-8113/45/11/115001',vazquez2000='10.1103/PhysRevLett.84.1316',ji1992='10.1103/PhysRevB.46.14519',kamieniarz1993='10.1088/0305-4470/26/2/009')
out=[]
for k,d in K.items():
    m=json.load(urllib.request.urlopen('https://api.crossref.org/works/'+d))['message']; time.sleep(.2)
    t=re.sub('<[^>]+>','',m['title'][0]).replace('&amp;','\\&'); a=' and '.join(f"{x.get('family','')}, {x.get('given','')}" for x in m['author'])
    f=dict(author=a,title='{'+t+'}',journal=m['container-title'][0].replace('&amp;','\\&'),volume=m.get('volume'),pages=(m.get('page') or m.get('article-number') or '').replace('-','--'),year=str(m['issued']['date-parts'][0][0]),doi=m['DOI'])
    out.append('@article{%s,\n'%k+',\n'.join(f'  {x} = {{{y}}}' for x,y in f.items() if y)+'\n}\n'); print(k,'|',a[:50],'|',t[:60],'|',f['journal'][:30],f['volume'],f['pages'],f['year'])
out.append('@misc{vazquez2026code,\n  author = {Vazquez, Alexei},\n  title = {{Ising model on recursive partitions: code and data}},\n  howpublished = {\\url{https://github.com/av2atgh/scalerich/tree/master/ising}},\n  year = {2026}\n}\n')
s='\n'.join(out)
for a,b in (('P01002--P01002','P01002'),('Weiss, Viola','Wei{\\ss}, Viola'),('Farkas Á.','Farkas {\\\'A}.'),('Blote, H W J','Bl{\\"o}te, H W J'),('Reis, F. D. A. Aarão','{Aar{\\~a}o Reis}, F. D. A.')): s=s.replace(a,b)
open('references.bib','w').write(s)
