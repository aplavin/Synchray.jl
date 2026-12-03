module AdaptExt

using Synchray: CombinedMedium, CameraOrtho, setproperties
import Adapt

Adapt.adapt_structure(to, cm::CombinedMedium) = CombinedMedium(Adapt.adapt(to, cm.objects))

Adapt.adapt_structure(to, cam::CameraOrtho) = setproperties(cam; xys=Adapt.adapt(to, cam.xys), mapfunc=map)

end
