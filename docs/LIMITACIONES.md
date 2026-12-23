# Limitaciones conocidas de slipcircle

Lo que el paquete no hace o hace de forma simplificada.

- La búsqueda del círculo crítico es una malla de centros y radios seguida de un refinado Nelder-Mead. Con Spencer, Morgenstern-Price y Janbu generalizado la malla se filtra con Bishop. Las superficies no circulares no entran en la búsqueda. El fondo se limita a `max_depth_below_toe` veces la altura (0,5 por defecto): si el resultado trae `limited_by_depth = True`, el mínimo puede estar más abajo y hay que ampliar el límite.
- Se descartan los círculos con m_α < 0,2 en alguna dovela, donde la normal de Bishop no es fiable.
- El terreno debe ascender hacia +x. Para un talud que baja hacia la derecha usa `Slope.mirrored()`.
- `Slope.layer_at_depth` mide por defecto la profundidad desde la superficie local (`layer_reference="surface"`): las interfaces son paralelas al perfil. Para estratos horizontales cortados por el talud (terraplén sobre blando, desmonte en estratos horizontales) usa `layer_reference="elevation"` con las profundidades bajo y = 0. `slope_from_foundation_spec` y la API usan el valor por defecto salvo que se indique otro.
- Bajo el nivel de agua el suelo pesa `sat_unit_weight`. Si no se da, vale `unit_weight` y el peso saturado queda sin contar.
- Las presiones de poros son datos (freático, piezométrica, r_u); no hay red de flujo. No se modela agua exterior: un freático por encima del terreno delante del pie da presiones intersticiales sin el peso ni los empujes de la lámina de agua y un FS artificialmente bajo.
- `PseudoStaticAnalysis` (Bishop pseudo-estático) aplica W_h en la base de la dovela y usa W sin (1 − k_v) en el momento motriz: es el más conservador. Spencer y M-P con `kh` aplican W_h en el centroide. Las cifras en el talud de Duncan y Wright con k_h = 0,10 y k_v = 0,05 están en la última línea de su caso de uso.
- `PseudoStaticAnalysis.newmark_displacement` (Ambraseys-Menu) es una estimación mediana de cribado. Calcula k_y sobre la superficie dada, con k_v = 0. El límite de 0,30 m es un valor por defecto y no procede de EN 1998-5.
- `mononobe` es una cuña de talud indefinido con la gravedad aparente girada ψ, no el K_AE de un muro.
- El refuerzo entra como momento resistente constante (tensión de diseño limitada por anclaje o por el elemento), sin interacción con la deformación; con polilíneas solo lo aplica Janbu generalizado. `tau_bond` se usa tal cual, sin reducirlo por la tensión normal. La fuerza de un bulón se divide por `spacing_h`, que vale 1 m si no se indica. No se comprueba la cabeza del bulón ni su arrancamiento dentro de la masa deslizante.
- `drains_casagrande` usa una fórmula cuya fuente no se ha localizado: avisa con `UserWarning` y no sirve para dimensionar.
- `fs_by_code` es una tabla de mínimos sin contrastar con el texto de cada norma.
- `bray_travasarou` se declara `experimental`: ecuación publicada reproducida, sin calibración propia.
