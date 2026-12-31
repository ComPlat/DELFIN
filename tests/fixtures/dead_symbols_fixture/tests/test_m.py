from delfin.tested_only import tested_func

def test_used_in_own_file():
    assert tested_func() == 42
