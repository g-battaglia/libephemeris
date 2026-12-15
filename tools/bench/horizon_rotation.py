# SPDX-License-Identifier: AGPL-3.0
"""Independent apparent-rotation predictions (degrees and UT1 Julian days).

Call with the *prior* installed runtime. No candidate values, accepted counts,
field masks derived from a diff, or candidate-generated fixtures enter here.
"""
import math


HOUSE_APIS = ('houses', 'houses_ex', 'houses_ex2', 'houses_with_fallback')
RISE_APIS = ('rise_trans', 'rise_trans_true_hor')
LOCAL_APIS = ('sol_eclipse_how', 'lun_eclipse_how', 'sol_eclipse_when_loc', 'lun_eclipse_when_loc')
APIS = (*HOUSE_APIS, *RISE_APIS, *LOCAL_APIS, 'sol_eclipse_where', 'sidtime', 'sidtime0')


def complement(lib, ut):
    import erfa
    tt = ut + lib.deltat(ut)
    day = math.floor(tt)
    return math.degrees(erfa.eect00(day, tt-day))


def rotate_horizon(lib, attr, site, ut):
    """Rotate only the hour angle; a horizon-frame change does not move the observer."""
    import erfa
    # ERFA azimuth is measured east from north. Public eclipse azimuth is
    # measured west from south. Apply the correction about the celestial pole.
    az, alt = map(math.radians, ((attr[4]+180) % 360, attr[5]))
    lat = math.radians(site[1])
    ha, dec = erfa.ae2hd(az, alt, lat)
    az, alt = erfa.hd2ae(ha + math.radians(complement(lib, ut)), dec, lat)
    true_alt = math.degrees(alt)
    pressure = 1013.25 * (1.-.0065*site[2]/288.)**5.255
    def apparent(h):
        return lib.refrac_extended(h, site[2], pressure, 10., .0065)[0]
    result = list(attr)
    result[4:7] = [(math.degrees(az)+180) % 360, true_alt,
                   attr[6] + (apparent(true_alt)-apparent(attr[5]))]
    return tuple(result)


def shift_site(site, degrees):
    return [site[0]+degrees, *site[1:]]


def expected(lib, api, args, before):
    """Predict a complete result for a successful geometric corpus call.

    This is a controlled differential experiment, not an independent eclipse
    ephemeris. The old runtime supplies the unchanged orbit, refraction law
    and solvers. Earth orientation is independently transported with ERFA.
    """
    ut = args[0]
    fn = getattr(lib, api)
    if api in ('sidtime', 'sidtime0'):
        return (before + complement(lib, ut)/15) % 24
    if api == 'houses_ex2':
        # A constant longitude displacement is valid for position but misses
        # the time derivative of the complementary terms in the ARMC speed.
        def sample(epoch):
            return lib.houses_ex(epoch, args[1], args[2]+complement(lib, epoch), *args[3:])

        h = 1/4096  # public UT1 rate stencil, days
        center = sample(ut)
        minus, plus = sample(ut-h), sample(ut+h)
        fine_minus, fine_plus = sample(ut-h/2), sample(ut+h/2)

        def rates(a, b, step):
            diff = [math.remainder(y-x, 360.) for x, y in zip(a, b, strict=True)]
            if any(abs(d) >= 1. for d in diff):
                raise ValueError('unsupported discontinuous house stencil')
            return [d/(2*step) for d in diff]

        cusps = rates(minus[0], plus[0], h)
        coarse = rates(minus[1], plus[1], h)
        fine = rates(fine_minus[1], fine_plus[1], h/2)
        return (*center, tuple(cusps), tuple((4*f-c)/3 for f, c in zip(fine, coarse, strict=True)))
    if api in HOUSE_APIS:
        # Same local meridian orientation = old rotation at a displaced longitude.
        return fn(ut, args[1], args[2]+complement(lib, ut), *args[3:])
    if api in RISE_APIS:
        # Compute the rotation at the event, not at the start of the search.
        root = before[1][0]
        if not root:
            return before
        return fn(*args[:3], shift_site(args[3], complement(lib, root)))
    if api == 'sol_eclipse_where':
        flag, position, attr = before
        # Rotating the terrestrial frame moves the shadow to a *different
        # physical site*. Re-evaluate the disk geometry there before rotating
        # its horizontal directions. The smoke corpus contains central events.
        site = [position[0]-complement(lib, ut), position[1], 0.]
        local_flag, local = lib.sol_eclipse_how(ut, site)
        if not flag or not local_flag:
            raise ValueError('unsupported noncentral or invisible shadow')
        rotated = rotate_horizon(lib, local, site, ut)
        attrs = list(attr)
        for i in (0, 1, 2, 4, 5, 6, 7, 8):
            attrs[i] = rotated[i]
        return flag, (site[0], *position[1:]), tuple(attrs)
    if api in LOCAL_APIS:
        site = args[1]
        if api.endswith('_how'):
            return before[0], rotate_horizon(lib, before[1], site, ut)
        flag, times, attr = before
        updated = list(times)
        # Slots 8/9 of the local lunar search are Moon rise/set at the site;
        # the physical contacts do not change under a local frame rotation.
        if api == 'lun_eclipse_when_loc':
            for i in (8, 9):
                if times[i]:
                    updated[i] = fn(ut, shift_site(site, complement(lib, times[i])))[1][i]
        return flag, tuple(updated), rotate_horizon(lib, attr, site, times[0])
    raise ValueError(f'no rotation oracle for {api}')
