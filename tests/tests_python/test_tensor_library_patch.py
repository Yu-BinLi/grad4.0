"""Validate the isolated optional SVD patch without compiling on the local host."""
import unittest

from tools.prepare_tensor_library import patch_source


SOURCE = '''
subroutine SVD_TData_routine(indata,U,S,V,m,n,min_MN,cut,info)
integer::totallengthofmemory
lw=min_MN*min_MN+2*min_MN+max_MN
call DGESVD('S','S',m,n,ddata,m,sdata8,uddata,m,vddata,min_MN,dWORK,lw,INFO)
call DGESVD('S','S',m,n,ddata,m,S%dData,U%dData,m,V%dData,min_MN,dWORK,lw,INFO)
call ZGESVD('S','S',m,n,zdata,m,sdata8,uzdata,m,vzdata,min_MN,zWORK,lw,drw,INFO)
end subroutine
'''


class TensorLibraryPatchTests(unittest.TestCase):
    def test_default_keeps_existing_driver_and_workspace_fix(self):
        text, changes = patch_source(SOURCE)
        self.assertEqual(text.count('DGESVD'), 2)
        self.assertNotIn('DGESDD', text)
        self.assertIn('5*min_MN', text)
        self.assertEqual(changes['old'], 'lw=min_MN*min_MN+2*min_MN+max_MN')

    def test_divide_conquer_changes_only_real8_driver(self):
        text, changes = patch_source(SOURCE, 'gesdd')
        self.assertEqual(text.count("DGESDD('S',"), 2)
        self.assertEqual(text.count("if(INFO>0) then"), 2)
        self.assertEqual(text.count("call dcopy(length,indata%ddata,1,ddata,1)"), 2)
        self.assertEqual(text.count("call DGESVD('S','S'"), 2)
        self.assertIn("ZGESVD('S','S'", text)
        self.assertIn('4*min_MN*min_MN+7*min_MN', text)
        self.assertEqual(text.count('dWORK,lw,iw,INFO)'), 2)
        self.assertEqual(changes['svd_driver'], 'gesdd')

    def test_partial_driver_guards_the_truncation_and_restores_the_matrix_for_fallback(self):
        text, changes = patch_source(SOURCE, 'gesvdx')
        self.assertIn("call DGESVDX('V','V','I'", text)
        self.assertIn('cut2+1', text)
        self.assertIn('sdata8(cut2)-sdata8(cut2+1)', text)
        self.assertIn('call dcopy(length,indata%ddata,1,ddata,1)', text)
        self.assertIn("DGESDD('S',m,n,ddata,m,S%dData,U%dData", text)
        self.assertEqual(changes['svd_driver'], 'gesvdx')

    def test_rejects_unknown_driver_or_changed_source(self):
        for source, driver in ((SOURCE, 'unknown'), (SOURCE.replace('lw=min_MN', 'lw=other'), 'gesvd'),
                               (SOURCE.replace("call DGESVD('S','S',m,n,ddata,m,sdata8", "call OTHER('S','S',m,n,ddata,m,sdata8"), 'gesdd')):
            with self.subTest(driver=driver), self.assertRaises(ValueError):
                patch_source(source, driver)

    def test_native_gram_preserves_scaled_and_lapack_fallbacks(self):
        baseline, _ = patch_source(SOURCE, 'gesvdx-gram')
        native, changes = patch_source(SOURCE, 'gesvdx-gram-native')
        declaration = 'subroutine pbc_gram_factors('
        self.assertEqual(native.count(declaration), 1)
        self.assertEqual(native.count('subroutine pbc_gram_factors_scaled('), 1)
        self.assertIn('call pbc_gram_factors_scaled(', native)
        self.assertIn("call dsyrk('U',opposite,short,tall", native)
        self.assertTrue(native.startswith(baseline.replace(declaration, 'subroutine pbc_gram_factors_scaled(', 1)))
        self.assertEqual(changes['svd_driver'], 'gesvdx-gram-native')

    def test_gram_driver_uses_only_qualified_shape_and_keeps_both_fallbacks(self):
        text, changes = patch_source(SOURCE, 'gesvdx-gram')
        self.assertIn('min_MN==144.and.cut2==12', text)
        self.assertIn('max_MN==144.or.max_MN==768.or.max_MN==1728', text)
        self.assertIn('min_MN==400.and.cut2==20', text)
        self.assertIn('max_MN==400.or.max_MN==1620.or.max_MN==8000', text)
        self.assertIn('call pbc_gram_factors', text)
        self.assertIn('if(.not.partial_ok.and.cut2>0', text)
        self.assertIn('if(.not.partial_ok) call DGESDD', text)
        self.assertEqual(text.count('if(INFO>0) then'), 2)
        self.assertEqual(changes['svd_driver'], 'gesvdx-gram')


if __name__ == '__main__':
    unittest.main()
