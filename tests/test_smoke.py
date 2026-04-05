def test_import():
    import scnetgwas
    assert hasattr(scnetgwas, "run_pipeline")
