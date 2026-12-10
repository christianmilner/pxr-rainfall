def classFactory(iface):
    from .plugin import PXRPlugin
    return PXRPlugin(iface)
