#!/usr/bin/env python3
"""Small end-to-end tests using actual minimap2 and samtools. Python 3.8+."""
import sys, argparse, csv, gzip, json, os, random, shutil, subprocess as sp, tempfile
from pathlib import Path

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--tc',type=Path,required=True)
    p.add_argument('--rescuer',default='trackcluster-long-introns')
    p.add_argument('--cohort',action='store_true')
    a=p.parse_args()
    rescuer=Path(shutil.which(a.rescuer) or a.rescuer).resolve(strict=True)
    exe=Path(shutil.which(str(a.tc)) or a.tc).resolve(strict=True)
    with tempfile.TemporaryDirectory()as tmp:
        d=Path(tmp)
        def run(*args,good=True,**kwargs):
            x=sp.run(list(map(str,args)),cwd=tmp,capture_output=True,text=True,**kwargs)
            if (x.returncode==0) !=good:raise RuntimeError(str(args)+'\n'+x.stderr)
            return x.stdout
        rng=random.Random(775931)
        def seq(n):return ''.join(rng.choices('ACGT',k=n))
        f=['@HD\tVN:1.6\tSO:unsorted','@SQ\tSN:X\tLN:720000']
        g=list(seq(720000));ref=[];record={};truth=set();corrected={};controls=set()
        for j,s in enumerate('+-'):
            st=10000+j*330000; left=st+250; right=left+250000
            g[left:left+2],g[right-2:right]=('GT','AG') if s=='+' else ('CT','AC')
            g[right+250:right+252],g[right+448:right+450]=('GT','AG') if s=='+' else ('CT','AC')
            ref.append('\t'.join(map(str,['X',st,right+700,'T%d'%j,100,s,0,0,0,3,'250,250,250,','0,250250,250700,','none','none','none','-1,-1,-1,','isoform_anno','G%d'%j,'none','none'])))
            full=''.join(g[st:left]+g[right:right+250]+g[right+450:right+700])
            for i in range(26):
                rid='r%d_%d'%(j,i); plus=s=='+'
                if i<18:
                    # One clipped 5' side, otherwise exact. On the minus strand the corresponding genomic side is right.
                    start,cigar=(right,'250S250M200N250M') if plus else(st,'250M500S')
                    r=full;truth.add(rid)
                    corrected[rid]=('X',str(st+1),'250M250000N250M200N250M')
                elif i<22:
                    # Decoy 5' soft clips have no genomic counterpart.
                    start,cigar=right,'75S250M200N250M'
                    r=seq(75)+full[250:];controls.add(rid)
                else:
                    start,cigar=right,'250M200N250M'
                    r=full[250:];controls.add(rid)
                record[rid]='\t'.join(map(str,[rid,0 if plus else 16,'X',start+1,60,cigar,'*',0,0,r,'I'*len(r),'ts:i:44','MM:Z:A+a,0;','ML:B:C,221','MN:i:'+str(len(r)),'NM:i:0']))
        def write(path,lines): (d/path).write_text('\n'.join(lines)+'\n')
        write('ref.fa',['>X',''.join(g)]);write('ref.bed',ref)
        write('primary.sam',f+[record['r0_0'].replace('r0_0','badcigar').replace('250S250M','250S1N250M')]+list(record.values())+[record['r0_0'].replace('r0_0\t0\t','r0_0\t2048\t'),record['r0_1'].replace('r0_1\t0\t','r0_1\t256\t'),record['r0_2'].replace('r0_2','unknownmq').replace('\t60\t','\t255\t'),record['r0_3'].replace('r0_3','lowmq').replace('\t60\t','\t1\t')])
        run('samtools','view','-bo','input.bam','primary.sam')
        cmd=[rescuer,'-b','input.bam','--sample','S','-g','ref.fa','-r','ref.bed','-o','out']
        run(*cmd)
        x=json.loads((d/'out/summary.json').read_text())
        assert (x['eligible'],x['candidates'],x['replaced'])==(52,44,36),x
        assert x['invalid_cigar']==1 and x['skipped_mapq255']==1 and 'badcigar' in (d/'out/invalid.tsv').read_text()
        run(*cmd[:-1],'strict','--fail-on-invalid',good=False)
        assert not (d/'strict').exists()
        run(*cmd[:-1],'allmq','--min-mapq','0')
        assert json.loads((d/'allmq/summary.json').read_text())['eligible']==54
        y=run('samtools','view','out/merged.bam').splitlines()
        assert len(y)==len(record) and {k.split('\t')[0] for k in y}==record.keys()
        for ln in y:
            w=ln.split('\t');r=w[0];orig=record[r].split('\t')
            assert (w[1],w[9:11])==(orig[1],orig[9:11])
            assert all(m in w for m in orig[11:-1])
            if r in truth:assert (w[2],w[3],w[5])==corrected[r],w[:6]
            else:assert r in controls and w==orig
        with gzip.open(d/'out/decisions.tsv.gz','rt') as file:
            calls=list(csv.DictReader(file,delimiter='\t'))
            assert {r['read'] for r in calls if r['verdict']=='replace'}==truth
        run(*cmd[:-1],'unguided','--no-guide')
        assert json.loads((d/'unguided/summary.json').read_text())['replaced']==36
        # Frozen input + outputs are reused, changed settings and corruption must fail.
        run(*cmd)
        run(*cmd,'--max-intron','900000',good=False)
        (d/'out/reads.bed').write_text('intentional fixture damage\n')
        run(*cmd,good=False)
        # Duplicate eligible primary read and wrong-build names cannot publish a run.
        write('dup.sam',f+[record['r0_0']]*2)
        run('samtools','view','-bo','dup.bam','dup.sam')
        dup=cmd.copy();dup[dup.index('-b')+1]='dup.bam';dup[-1]='duptest'
        run(*dup,good=False)
        assert not (d/'duptest').exists()
        write('wrong.bed',[s.replace('X\t','Y\t') for s in ref])
        wrong=cmd.copy();wrong[-3]='wrong.bed';wrong[-1]='invalid'
        run(*wrong,good=False)
        assert not (d/'invalid').exists()
        # No visible long junction must be a true no-op.
        skip=cmd.copy();skip[-1]='none'
        run(*skip,'--old-max-intron','250000')
        assert sorted(run('samtools','view','none/merged.bam').splitlines())==sorted(record.values())
        assert json.loads((d/'none/summary.json').read_text())['candidates']==0
        if a.cohort:
            workflow=Path(__file__).resolve().parent/'long_intron_cohort.py'
            run('samtools','faidx','ref.fa')
            rows=['sample\tpanel\tlibrary_type\tbam\tgenome\treference\tpreset']
            for lib in ['A','B']:
                # Only A has a malformed alignment. Both before-arm peer
                # filters must agree on the skip policy, including clean B.
                bad=[record['r0_0'].replace('r0_0','Abadcigar').replace('250S250M','250S1N250M')] if lib=='A' else []
                write(lib+'.sam',f+bad+[lib+x for x in record.values()])
                run('samtools','sort','-o',lib+'.bam',lib+'.sam')
                run('samtools','index',lib+'.bam')
                rows.append(f'{lib}\tpanel\tdrna\t{lib}.bam\tref.fa\tref.bed\trna004')
            write('samples.tsv',rows)
            args=[sys.executable,workflow,'samples.tsv','--tc',exe,'--rescuer',rescuer,'--paired','--peer-recurrence','--out','cohort','--map-threads','1']
            def check(*v):
                try:run(*v)
                except Exception:
                    for log in (d/'cohort/logs').glob('*.log'):print(log.read_text()[-1600:],file=sys.stderr)
                    raise
            check(*args)
            check(*args,'--stage','cluster')
            run(*(v for v in args if v != '--peer-recurrence'), '--stage','cluster',good=False)
            for name in ['isoform_count.csv', 'assignment_evidence.tsv', 'unique_assignment.provenance.tsv',
                         'shared_reads.tsv', 'gene_id_ties.tsv']:
                assert len(list((d/'cohort/clustered').rglob('native_'+name+'.gz'))) == 4, name
            vals=list(csv.DictReader((d/'cohort/assignments.tsv').open(),delimiter='\t'))
            assert len(vals)==4 and all(int(r['eligible'])==52 for r in vals),vals
            invalid={r['sample']:int(r['invalid_cigar']) for r in csv.DictReader((d/'cohort/rescue.tsv').open(),delimiter='\t')}
            assert invalid=={'A':1,'B':0},invalid
            for arm in ('before','after'):
                logs='\n'.join(p.read_text() for p in (d/'cohort/logs').glob('panel.'+arm+'.*.log'))
                passes=[line for line in logs.splitlines() if ' refine-isoforms 'in line]
                assert len(passes)==4 and all(('--skip-invalid'in s)==(arm=='before')for s in passes),passes
            assert (d/'cohort/changes.tsv.gz').is_file()
            assert '多外显子' in (d/'cohort/REPORT.zh.md').read_text()
            assert (d/'cohort/genes.tsv').stat().st_size>0
            edges=list(csv.DictReader((d/'cohort/edge_review.tsv').open(),delimiter='\t'))
            assert len(edges)==2 and all(int(v['reads'])==36 and v['samples']=='2' and v['review']=='0' for v in edges)
            # Visible two-intron path containing a 17 nt exon. A competing path
            # on the wrong strand or in another gene must not affect the flag.
            from long_intron_report import alternatives, nested_calls, reference_scope
            ref_scope={'c:+:100-500':{'a','b'}}
            assert reference_scope('b','c:+:100-500',ref_scope)=='same_gene'
            assert reference_scope('z','c:+:100-500',ref_scope)=='other_gene_only'
            assert reference_scope('z','c:-:100-500',ref_scope)=='absent'
            check=list(csv.DictReader((d/'cohort/annotation_scope.tsv').open(),delimiter='\t'))
            assert len(check)==4 and {x['scope']for x in check}=={'same_gene','coordinate'}
            assert (d/'cohort/other_gene_matches.tsv').is_file()
            assert 'annotation_scope.tsv' in (d/'cohort/REPORT.zh.md').read_text()
            flagged=list(csv.DictReader((d/'cohort/subchain_counts.tsv').open(),delimiter='\t'))
            assert len(flagged)==2 and all(x['flagged']=='0' for x in flagged)
            assert (d/'cohort/subchain_review.tsv').is_file()
            # Plus/minus orientation and internal exon skipping are distinct.
            for strand in ('+', '-'):
                base='chr1:'+strand+':'
                parent=base+'1-50,51-270001,270002-270050,270060-270080'
                sub=base+'51-270001,270002-270050,270060-270080'
                skip=base+'51-270001,270060-270080'
                calls={('g',parent):12,('g',sub):3,('g',skip):11,('h',sub):4}
                ann={('g',parent)}
                nested=lambda:list(nested_calls(calls,{parent},ann,200000,1000000))
                expected=(1,0) if strand=='+' else (0,1)
                assert nested()==[('g',sub,3,1,parent,12,*expected)]
                assert not list(nested_calls(calls,{parent,sub},ann,200000,1000000))
                assert not list(nested_calls(calls,{parent},ann,300000,1000000))
                assert not list(nested_calls(calls,{parent},set(),200000,1000000))
                calls['g',parent]=0
                assert not nested()
            run(sys.executable,workflow,'samples.tsv','--tc',exe,'--rescuer',rescuer,'--out','solo','--map-threads','1')
            solo=list(csv.DictReader((d/'solo/subchain_counts.tsv').open(),delimiter='\t'))
            assert solo==[x for x in flagged if x['arm']=='after']
            k=('X','+','G0',10250,260250)
            alt=ref[0].split('\t')
            alt[3]='exon17'
            alt[10]='247,17,250,'
            alt[11]='0,100000,250252,'
            other=ref[0].split('\t')
            other[10]='249,250,250,'
            other[3]='adjacent'
            write('compete.bed',ref+['\t'.join(alt),'\t'.join(other)])
            near,short=alternatives(d/'compete.bed',[k])
            assert near[k]=={'10249-260250'} and short[k]=={'10247-110000,110017-260252'}
            from long_intron_support import Catalog, fits, parse_chain, parse_prefix
            assignments=list(csv.DictReader((d/'cohort/assignment_review.tsv').open(),delimiter='\t'))
            assert 'assignment_review.tsv' in (d/'cohort/REPORT.zh.md').read_text()
            assert not (d/'solo/assignment_review.tsv').exists()
            for v in assignments:
                assert int(v['assigned'])==sum(int(v[k]) for k in ('unique','shared','off_chain','no_junction'))
            u='X:+:1-12,42-250088'
            w='X:+:2-13,42-250088'
            altgene='X:+:1-12,42-250088,250185-250201'
            seen=Catalog({('G',u),('G',w),('H',altgene),('G','X:-:1-12,42-250088')})
            assert seen.classify('G',u)[1:]==({u},{u,w})
            assert seen.classify('G','X:+:42-250088')[1:]==({u,w},{u,w})
            assert seen.classify('G','X:+:single:1-30')==((),set(),set())
            assert parse_prefix('X:+:single:1-30')==parse_prefix(u)=='X:+'
            assert not fits(((1,12),(250185,250201)),parse_chain(altgene)[1],5)
            assert not fits(((7,12),),parse_chain(u)[1],5)
            assert fits(((6,12),),parse_chain(u)[1],5)
            # Exercise indexed slices on both strands without putting the
            # competing references into the mapper. No BAM may be changed.
            from long_intron_report import path_vote, path_review, junction_window
            from long_intron_cohort import read_sheet, sha
            assert not list(csv.DictReader((d/'cohort/path_review.tsv').open(),delimiter='\t'))
            assert 'path_review.tsv' in (d/'cohort/REPORT.zh.md').read_text()
            test=d/'paths'
            test.mkdir()
            (test/'rescued').symlink_to(d/'cohort/rescued',target_is_directory=True)
            header='panel\tgene\tchrom\tstrand\tgap\treads\tsamples\tother_nearby\talternative_short_exon\treview'
            genome=g.copy()
            fixtures=[header]
            for j,strand in enumerate('+-'):
                a0=10250+j*330000
                b0=a0+250000
                x=a0+500
                seq5=g[a0-3:a0]+g[b0:b0+2]
                genome[x:x+5]=seq5
                genome[x+50:x+55]=[{'A':'C','C':'T','G':'A','T':'G'}[n] for n in seq5]
                competing='|'.join(f'{a0-3}-{u},{u+n}-{b0+2}' for u,n in [(x,5),(x+50,5),(x+100,7)])
                fixtures.append(f'panel\tG{j}\tX\t{strand}\t{a0}-{b0}\t36\t2\t.\t{competing}\t1')
            write('paths/edge_review.tsv',fixtures)
            write('test.fa',['>X',''.join(genome)])
            run('samtools','faidx','test.fa')
            sample_rows=read_sheet(d/'samples.tsv')
            for r in sample_rows:r['genome']=d/'test.fa'
            paths=[test/'rescued'/lib/'merged.bam' for lib in ('A','B')]
            old_hashes=[sha(x) for x in paths]
            path_review(test,sample_rows)
            assert [sha(x) for x in paths]==old_hashes
            paths=list(csv.DictReader((test/'path_review.tsv').open(),delimiter='\t'))
            assert len(paths)==6 and all(r['reads']=='36' and r['samples']=='2' for r in paths)
            for strand in '+-':
                pairs=[r for r in paths if r['strand']==strand]
                assert all(sum(int(r[k]) for r in pairs)==36 for k in ('direct','direct_q20','different_length','identical'))
                assert {r['differences'] for r in pairs}=={'0','5','.'}
            sig=(3,253,3,2,'CTAGT','CTAAT')
            fields=['id','0','X','1','60','1S1M1=1X250N2M','*','0','0','TCTAAT','IIIIII']
            assert path_vote(sig,junction_window(fields,sig))==('alternative',True)
            fields[10]='*'
            assert path_vote(sig,junction_window(fields,sig))==('alternative',False)
            fields[5]='1S2M1I1M250N2M'
            assert path_vote(sig,junction_window(fields,sig))==('not_callable',False)
            assert path_vote(sig,('CTATT','IIIII'))==('neither',False)
            assert path_vote(sig,('CTANT','IIIII'))==('not_callable',False)
            assert path_vote(sig[:-1]+('CTANT',),('CTAAT','IIIII'))==('unclear_reference',False)
            assert path_vote(sig,('CTAGT','55555'))==('direct',True)
            assert path_vote(sig,('CTAGT','55545'))==('direct',False)
            alt[5]='-'
            other[17]='different'
            write('separate.bed',ref+['\t'.join(alt),'\t'.join(other)])
            near,short=alternatives(d/'separate.bed',[k])
            assert not near[k] and not short[k]
            assert alternatives(d/'ref.bed',[])==({},{})
            write('dup.tsv',[rows[0],rows[1],rows[2].replace('B.bam','A.bam')])
            bad=args.copy();bad[2]='dup.tsv'
            run(*bad,good=False)
            (d/'cohort/clustered/panel/after/part001/A/raw.tsv.gz').write_bytes(b'test corruption')
            run(*args,'--stage','cluster',good=False)
        print(json.dumps(dict(workflow=a.cohort,expected=36,correct=36,decoy_or_short=16,wrong_changes=0,duplicate_refused=True,wrong_build_refused=True,corruption_refused=True,masked_noop=True,edge_review=a.cohort,path_review=a.cohort,assignment_review=a.cohort,annotation_scope=a.cohort,subchain_review=a.cohort,invalid_audited=True,mapq0_checked=True)))
if __name__=='__main__':main()
