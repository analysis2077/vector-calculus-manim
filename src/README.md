# 用 Manim 重新渲染

主入口是 [vector_calculus.py](vector_calculus.py)。项目使用 Manim Community 的 Cairo 渲染器。每个场景由一个 ValueTracker 控制时间，公式使用 MathTex，中文字幕用 Text。摄像机在同一帧中绘制曲面、球面、圆盘、流线和缓存的文字轮廓。

## 运行环境

本机制作时使用 Python 3.14、Manim Community 0.22.1、PyAV 19.0.2、TeX Live 2026，以及 Noto Sans SC、Bahnschrift 两款字体。复制到其他电脑时，需安装 Manim 的运行依赖，并让 latex 和 dvisvgm 可从命令行调用。没有相同字体时可修改 stage.py 顶部的 FONT 和 LATIN。已导出的 MP4、PNG 和 SVG 可以独立使用。

## 本机 PowerShell 命令

在 src 文件夹打开 PowerShell。以下几条命令可按需要选用。重新制作全套素材会更新上一级目录中的同名视频和图片。

```powershell
$pythonManim = 'C:\Manim\manim-math\.venv\Scripts\python.exe'

# 在 _check 里快速查看梯度段第 17、40、46、52 秒
& $pythonManim preview.py g 17 40 46 52

# 单独渲染一段，结果在 media/videos/vector_calculus/1080p30
& $pythonManim -m manim vector_calculus.py GradientLesson

# 只输出所有 PNG 与 SVG
& $pythonManim deliver.py --stills-only

# 重新渲染全部场景，生成四个分段、带章节的合辑和静态图
& $pythonManim deliver.py --render
```

## 文件索引

| 场景名 | 模块 | 预览代号 | 时长 |
| --- | --- | --- | --- |
| GradientLesson | gradient.py | g | 72 秒 |
| DivergenceLesson | divergence.py | d | 81 秒 |
| CurlLesson | curl.py | c | 93 秒 |
| ComparisonLesson | review.py | r | 33 秒 |

每一段开头的字幕表给出了字幕的起始秒数。图形和公式的关键时间在同一模块内。修改片长时要同步更新 vector_calculus.py 的 length、deliver.py 的 PARTS 和相应字幕的结束时间。图示的选帧时间在 deliver.py 的 STILLS 表内。动画采用正交投影，角度和投影矩阵在 stage.py 中定义。
