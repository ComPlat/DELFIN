"""The calculations browser, by responsibility.

``tab_calculations_browser.create_tab`` builds the Calculations, Archive and
Office tabs.  Sections that do not need to live inside that builder move here,
one module per responsibility; the builder keeps a call-time delegation under
each name its body still calls.  Nothing is imported here: the package is only
a namespace, so importing one module does not load the others.
"""
