import os, sys, unittest
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)

PDB = """MODEL     1
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.400   0.000   0.000  1.00  0.00           C
HETATM    3  O   HOH A   2       3.000   0.000   0.000  1.00  0.00           O
HETATM    4 ZN    ZN A   3       4.000   0.000   0.000  1.00  0.00          ZN
ENDMDL
MODEL     2
ATOM      1  N   GLY A   1       9.000   9.000   9.000  1.00  0.00           N
ENDMDL
END
"""

class Research(unittest.TestCase):
    def test_model_selection(self):
        import dockflow as D
        prot, hets = D.parse(PDB, model=1)
        self.assertEqual(len(prot), 2)
        self.assertIn(("HOH", "A", "2"), hets)
        prot2, _ = D.parse(PDB, model=2)
        self.assertEqual(len(prot2), 1)
        self.assertIn("GLY", prot2[0])
        with self.assertRaises(ValueError):
            D.parse(PDB, model=3)

    def test_mmcif_conversion(self):
        import dockflow as D, gemmi
        st = gemmi.Structure(); st.name = "test"
        model = gemmi.Model("1"); chain = gemmi.Chain("A")
        res = gemmi.Residue(); res.name = "ALA"; res.seqid = gemmi.SeqId('1')
        atom = gemmi.Atom(); atom.name = "CA"; atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(1, 2, 3)
        res.add_atom(atom); chain.add_residue(res); model.add_chain(chain); st.add_model(model)
        cif = st.make_mmcif_document().as_string()
        pdb = D.cif_to_pdb_text(cif)
        self.assertIn("ALA", pdb)

    def test_variants(self):
        import dockflow as D
        self.assertTrue(D.protonate_smiles("CC(=O)O", 7.4))
        taut = D.enumerate_variants("CC(=O)CC(C)=O", tautomers=True)
        self.assertGreaterEqual(len(taut), 1)
        stereo = D.enumerate_variants("CC(O)C(O)C", stereoisomers=True)
        self.assertGreater(len(stereo), 1)

    def test_benchmark_summary(self):
        import benchmark as B
        s = B.summarise([{"top_rmsd": 1.0}, {"top_rmsd": 3.0}])
        self.assertEqual(s["success_rate_rmsd_le_2A"], 0.5)
        self.assertEqual(s["median_top_rmsd"], 2.0)

if __name__ == "__main__":
    unittest.main()
