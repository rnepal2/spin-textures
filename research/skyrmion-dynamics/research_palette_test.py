"""Readability and parity checks for the shared dark/light palette."""
import unittest

from research_palette import palette


def contrast(a, b):
    def luminance(h):
        rgb = [int(h[i:i+2], 16)/255 for i in (1, 3, 5)]
        linear = [c/12.92 if c <= .04045 else ((c+.055)/1.055)**2.4 for c in rgb]
        return sum(v*w for v,w in zip(linear, (.2126,.7152,.0722)))
    lo, hi = sorted((luminance(a), luminance(b)))
    return (hi+.05)/(lo+.05)


class ScientificPaletteTests(unittest.TestCase):
    def test_same_roles_and_readable_labels(self):
        self.assertEqual(palette("dark").keys(), palette("light").keys())
        for theme in ("dark","light"):
            c = palette(theme)
            for surface in ("bg","panel"):
                for token in ("ink","muted","accent"):
                    self.assertGreaterEqual(contrast(c[surface],c[token]),4.5,(theme,surface,token))

    def test_route_and_spin_colors_have_contrast(self):
        for theme in ("dark","light"):
            c = palette(theme)
            for role in ("collapse","escape","spin_down","spin_up"):
                self.assertGreaterEqual(contrast(c["panel"],c[role]),3,(theme,role))
