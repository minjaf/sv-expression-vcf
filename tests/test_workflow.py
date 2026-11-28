import unittest
from types import SimpleNamespace

from svexpr.__main__ import Gene, target_geometry
from svexpr.scoring import Model, summaries
from svexpr.variants import common_exons, junction_start, native_start, parse, rc


class Fasta:
    seq = {"a":"ACGATGCAGTCTACAGTT", "b":"ATCCACGATATGCCGAAT"}
    lengths = {k:len(v) for k,v in seq.items()}

    def fetch(self, chrom, start, end):
        if chrom not in self.lengths or not 0 <= start <= end <= self.lengths[chrom]:
            raise ValueError("Outside reference")
        return self.seq[chrom][start:end]


class VariantTests(unittest.TestCase):
    def setUp(self):
        self.fa = Fasta()

    def variant(self, alt, info=".", pos=8, ref="A", **kwargs):
        return parse(f"a\t{pos}\tevent\t{ref}\t{alt}\t.\tPASS\t{info}",self.fa,**kwargs)

    def test_literals(self):
        for alt in ["T","ATG"]:
            self.assertEqual(self.variant(alt).alleles(self.fa),("A",alt))
        self.assertEqual(self.variant("A",ref="AGT").alleles(self.fa),("AGT","A"))

    def test_symbolic_alleles(self):
        seq = self.fa.seq["a"][8:13]
        self.assertEqual(self.variant("<INV>","END=13").alleles(self.fa),("A"+seq,"A"+rc(seq)))
        self.assertEqual(self.variant("<DEL>","SVLEN=-5").alleles(self.fa),("A"+seq,"A"))
        eg=self.variant("<DUP:TANDEM>","END=13;SVLEN=5")
        ref,alt=eg.alleles(self.fa)
        result=self.fa.seq["a"][:7]+alt+self.fa.seq["a"][7+len(ref):]
        self.assertEqual(result,self.fa.seq["a"][:8]+seq+seq+self.fa.seq["a"][13:])
        with self.assertRaisesRegex(ValueError,"topology"):
            self.variant("<DUP>","END=13")

    def test_four_breakend_orientations_with_insert(self):
        # 1-based local anchor 8, remote anchor 9. Compare to hand-picked
        # inclusive partner sequences, preserving inserted nucleotides.
        for alt, expected in [
            ("AC[b:9[", "TGCA"+"C"+"TAT"),
            ("AC]b:9]", "TGCA"+"C"+"ATC"),
            ("]b:9]CA", "CGAT"+"C"+"AGT"),
            ("[b:9[CA", "CATA"+"C"+"AGT"),
        ]:
            with self.subTest(alt=alt):
                ev=self.variant(alt)
                # start0=4 for left-side and 2 for right-side records.
                start=4 if ev.local_left else 2
                ref,seq=ev.junction(self.fa,start,8)
                self.assertEqual(ref,self.fa.seq["a"][start:start+8])
                self.assertEqual(seq,expected)

    def test_explicit_rejections(self):
        for alt, info in [("<DEL>","END=99"),("<DEL>","END=13;SVLEN=-4"),("G,C","."),
                          ("A.", "."),("A[b:50[","."),("T", "CIPOS=-10,0"),
                          ("<INS>", "."),("A[b:6]", "."),("<INV>","IMPRECISE;END=13")]:
            with self.subTest(alt=alt,info=info), self.assertRaises(ValueError):
                self.variant(alt,info)
        with self.assertRaisesRegex(ValueError,"REF disagrees"):
            self.variant("T",ref="G")

    def test_fixed_mask_and_window_bounds(self):
        e=self.variant("A]b:9]")
        self.assertEqual(common_exons(e,[(2,3),(3,5),(5,8),(8,10)],[1,3],8),[(3,5),(5,8)])
        with self.assertRaisesRegex(ValueError,"No complete"):
            common_exons(e,[(0,2)],[3],8)
        with self.assertRaisesRegex(ValueError,"do not fit"):
            native_start(self.variant("T"),SimpleNamespace(start=17,end=18,strand="+"),18,0,width=8)
        right=self.variant("]b:9]A")
        self.assertEqual(common_exons(right,[(5,6),(7,8),(9,11)],[2,3],8),[(7,8)])

    def test_missing_outputs_and_gtex(self):
        rows=[dict(lnfc=s,track=t,track_strand=".",context="c",gtex_tissue=g)
              for s,t,g in [(3.,"a","A"),(-5.,"b","A"),(-2.,"c","B")]]
        results=summaries(rows,["c","q"],True)
        self.assertEqual(next(r for r in results if r["row_type"]=="gtex_signed_peak")["lnfc"],-5.)
        self.assertEqual(next(r for r in results if r["row_type"]=="gtex_balanced_median")["lnfc"],-1.5)
        self.assertIsNone(next(r for r in results if r["context"]=="q")["lnfc"])

    def test_stranded_and_observed(self):
        ag2=Model.__new__(Model)
        ag2.name="ag2"
        row={"imputation_mode":"observed","biosample_curie":"c"}
        self.assertIsNotNone(ag2.annotation(("t","."),row,"-",["c"]))
        self.assertIsNone(ag2.annotation(("t","+"),row,"-",["c"]))
        self.assertIsNone(ag2.annotation(("t","."),dict(row,imputation_mode="imputed_supported"),"-",["c"]))

    def test_missing_transcript(self):
        gene=Gene("g","+",1,13)
        gene.transcripts["TX.1"]={(3,5),(7,9)}
        with self.assertRaisesRegex(ValueError,"requires a single"):
            list(target_geometry(self.variant("A]b:9]"),gene,"OTHER",self.fa,[0]))

    def test_near_telomere_and_short_donor(self):
        variant=self.variant("C[b:9[",pos=2,ref="C")
        self.assertEqual(junction_start(variant,self.fa.lengths,0,8),0)
        self.assertEqual(len(variant.junction(self.fa,0,8)[1]),8)
        short=self.variant("C[b:18[",pos=2,ref="C")
        with self.assertRaisesRegex(ValueError,"No full reference"):
            junction_start(short,self.fa.lengths,0,8)

    def test_partial_gene_window_shift(self):
        ev = self.variant("T")
        gene = Gene("g","+",5,17)
        self.assertNotEqual(native_start(ev,gene,18,0,8),native_start(ev,gene,18,-2,8))


if __name__ == "__main__":
    unittest.main()
