"""Named elastic sections and directional springs.
Plastic moduli are accepted for construction only.
"""
from . import steel


class Elastic:
    def add_steel_section(self, name, A=None, Iy=None, Iz=None, J=None, Zy=None, Zz=None,
                          material_name=None):
        if material_name is not None and material_name not in self.materials:
            raise KeyError(material_name)
        if A is None and Iy is None and Iz is None and J is None:
            return self._insert(self.sections, name, steel(name)["section"], "S")
        return self.add_section(name, A, Iy, Iz, J)

    def def_support_spring(self, node_name, dof, stiffness, direction=None):
        node = self.nodes[node_name]
        index = "DX DY DZ RX RY RZ".split().index(dof)
        node.support_sign[index] = {None: 0, "+": 1, "-": -1}[direction]
        node.springs[index] = stiffness

    def add_spring(self, name, i_node, j_node, ks, tension_only=False, comp_only=False):
        from .member import Member
        ends = [self.nodes[k] for k in (i_node, j_node)]
        member = Member(len(self.members), ends, dict(e=1., g=1., nu=0., density=0.),
                        dict(a=1., iy=1., iz=1., j=1.), 0.)
        member.data.update(axial_spring=ks, tension_only=tension_only, compression_only=comp_only)
        member.ea = ks*member.L()
        key = self._insert(self.members, name, member, "K")
        self.springs[key] = member
        return key

    def analyze(self, log=False, check_stability=True, check_statics=False, max_iter=30,
                sparse=True, combo_tags=None):
        if log or not check_stability or check_statics or not sparse or combo_tags:
            raise NotImplementedError("analysis options")
        self._static(False, max_iter)
