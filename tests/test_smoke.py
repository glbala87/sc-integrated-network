def test_import():
    import sc_integrated_network
    assert hasattr(sc_integrated_network, "run_pipeline")
